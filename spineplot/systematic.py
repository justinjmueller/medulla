from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import time
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import awkward as ak
import numpy as np
import pandas as pd
from scipy import sparse
import uproot

from variable import Variable


def build_multisigma_interp_matrix(
    sigma_levels: np.ndarray,
    random_sigmas: np.ndarray,
) -> np.ndarray:
    """
    Build the exact piecewise-linear interpolation matrix M of shape
    (len(sigma_levels), len(random_sigmas)) such that for any (N, K)
    matrix W of per-event sigma weights,

        (W @ M)[i, u] == np.interp(random_sigmas[u], sigma_levels, W[i])

    to machine precision (including clamping outside [sigma_levels[0],
    sigma_levels[-1]]).

    Because matrix multiplication is associative, binning first and then
    multiplying by M—i.e. (B @ W) @ M—produces the exact same universe
    histograms as interpolating every event first and then binning, while
    reducing work from O(N * nuniv) to O(N * K + nbins * K * nuniv).
    """
    xp = np.asarray(sigma_levels, dtype=np.float64)
    z = np.asarray(random_sigmas, dtype=np.float64)
    k = xp.shape[0]
    u = z.shape[0]
    M = np.zeros((k, u), dtype=np.float64)

    low = z <= xp[0]
    high = z >= xp[-1]
    mid = ~(low | high)

    M[0, low] = 1.0
    M[-1, high] = 1.0

    if np.any(mid):
        z_mid = z[mid]
        idx = np.searchsorted(xp, z_mid, side='right') - 1
        idx = np.clip(idx, 0, k - 2)
        dx = xp[idx + 1] - xp[idx]
        t = (z_mid - xp[idx]) / dx
        cols = np.flatnonzero(mid)
        M[idx, cols] = 1.0 - t
        M[idx + 1, cols] = t

    return M


def _detect_repeated_width(
    arr_2d: np.ndarray,
    expected_period: Optional[int] = None,
) -> int:
    """
    Detect if each row of `arr_2d` (shape (M, L)) consists of exact periodic
    repeats of a shorter vector of length P (e.g., caused by the legacy
    `trees.cc` loop pushing weights once per `[[sysvar]]`).

    Returns the deduplicated width P (or L if no exact repeat is confirmed).
    """
    if arr_2d.ndim != 2 or arr_2d.shape[0] == 0:
        return arr_2d.shape[1] if arr_2d.ndim == 2 else 0

    m, L = arr_2d.shape
    if L <= 1:
        return L

    # Fast path when a companion `_sigma` branch tells us the exact expected width.
    if expected_period is not None and 0 < expected_period < L and (L % expected_period == 0):
        r = L // expected_period
        reshaped = arr_2d.reshape(m, r, expected_period)
        if np.array_equal(reshaped, np.broadcast_to(reshaped[:, :1, :], reshaped.shape)):
            return expected_period

    # For multisim (or without companion _sigma), require at least one
    # non-constant row so an all-1.0 chunk never falsely collapses to width 1.
    row_varies = np.ptp(arr_2d, axis=1) > 0
    if not np.any(row_varies):
        return L

    sample = arr_2d[row_varies]
    # Check candidate repeat factors r >= 2 (largest r / smallest period P first,
    # preferring factors that divide L cleanly).
    divisors = []
    for d in range(1, int(np.sqrt(L)) + 1):
        if L % d == 0:
            divisors.append(d)
            if d * d != L:
                divisors.append(L // d)
    divisors.sort()

    for P in divisors:
        if P == L:
            break
        r = L // P
        reshaped = sample.reshape(sample.shape[0], r, P)
        if np.array_equal(reshaped, np.broadcast_to(reshaped[:, :1, :], reshaped.shape)):
            return P

    return L


def _extract_2d_chunk(
    ak_arr: ak.Array,
    chunk_mask: np.ndarray,
    slice_width: Optional[int] = None,
) -> Tuple[np.ndarray, int]:
    """
    Convert a jagged/fixed-width awkward array chunk into a 2D float64 NumPy
    array for the selected rows (`chunk_mask`), optionally slicing to the
    first `slice_width` columns before copying into float64.
    """
    n_rows = len(ak_arr)
    if n_rows == 0 or not np.any(chunk_mask):
        return np.empty((0, 0), dtype=np.float64), 0

    counts = ak.to_numpy(ak.num(ak_arr))
    first_len = int(counts[0])
    if np.all(counts == first_len):
        # Fast zero-copy reshape on the underlying flat buffer.
        flat = ak.to_numpy(ak.flatten(ak_arr))
        view_2d = flat.reshape(n_rows, first_len)
        if slice_width is not None and slice_width < first_len:
            out = np.asarray(view_2d[chunk_mask, :slice_width], dtype=np.float64)
        else:
            out = np.asarray(view_2d[chunk_mask], dtype=np.float64)
        return out, first_len

    # Fallback for genuinely ragged chunks (should not happen in normal files).
    sel = ak_arr[chunk_mask]
    if slice_width is not None:
        sel = sel[:, :slice_width]
    out = np.asarray(ak.to_numpy(sel), dtype=np.float64)
    return out, out.shape[1]


def _default_chunk_size(
    tree,
    branch_name: str,
    target_uncompressed_bytes: int = 128 * 1024 * 1024,
) -> int:
    """
    Choose a safe streaming chunk size (in entries) so each decompressed chunk
    stays around `target_uncompressed_bytes` (default ~128 MB).
    """
    n_entries = tree.num_entries
    if n_entries == 0:
        return 1000
    try:
        uncomp = tree[branch_name].uncompressed_bytes
    except Exception:
        uncomp = 0
    if uncomp <= 0:
        return min(n_entries, 20000)
    bytes_per_entry = max(uncomp / n_entries, 1.0)
    est = int(target_uncompressed_bytes / bytes_per_entry)
    return max(250, min(n_entries, est))


def _process_single_branch(
    rf_path: str,
    tree_path: str,
    branch_name: str,
    var_specs: List[Tuple[str, np.ndarray, np.ndarray, int, np.ndarray]],
    presel_mask: np.ndarray,
    nuniv: int = 1000,
    chunk_size: Optional[int] = None,
    expected_sigma_len: Optional[int] = None,
) -> Tuple[str, Dict[str, np.ndarray], float]:
    """
    Stream a single systematic branch from `rf_path[tree_path]`, automatically
    deduplicating any exact periodic repeats, accumulate binned histograms
    across all variables simultaneously via sparse matrix multiplication, and
    compute exact covariance matrices and one-bin fractional uncertainty.
    """
    t_start = time.time()
    with uproot.open(rf_path) as rf:
        tree = rf[tree_path]
        n_entries = tree.num_entries
        step = chunk_size if chunk_size is not None else _default_chunk_size(tree, branch_name)

        n_sel_total = int(np.sum(presel_mask))
        # Accumulators per variable (initialized on first non-empty chunk).
        h_acc: Optional[Dict[str, np.ndarray]] = None
        eff_width: Optional[int] = None
        raw_width: Optional[int] = None

        entry_offset = 0
        sel_offset = 0
        for chunk in tree.iterate([branch_name], step_size=step, library='ak'):
            ak_arr = chunk[branch_name]
            n_chunk = len(ak_arr)
            cmask = presel_mask[entry_offset : entry_offset + n_chunk]
            entry_offset += n_chunk
            n_sel_chunk = int(np.sum(cmask))
            if n_sel_chunk == 0:
                continue

            if eff_width is None:
                # Inspect the first non-empty chunk to detect periodic repeats.
                w_full, raw_width = _extract_2d_chunk(ak_arr, cmask, slice_width=None)
                eff_width = _detect_repeated_width(w_full, expected_period=expected_sigma_len)
                if eff_width < w_full.shape[1]:
                    w_chunk = np.ascontiguousarray(w_full[:, :eff_width])
                else:
                    w_chunk = w_full
                h_acc = {
                    vkey: np.zeros((nbins, eff_width), dtype=np.float64)
                    for vkey, _, _, nbins, _ in var_specs
                }
            else:
                w_chunk, _ = _extract_2d_chunk(ak_arr, cmask, slice_width=eff_width)

            end_sel = sel_offset + n_sel_chunk
            for vkey, bin_idx, valid, nbins, _ in var_specs:
                bi_c = bin_idx[sel_offset:end_sel]
                val_c = valid[sel_offset:end_sel]
                if not np.any(val_c):
                    continue
                bi_v = bi_c[val_c]
                w_v = w_chunk[val_c]
                m = bi_v.shape[0]
                B = sparse.csr_matrix(
                    (np.ones(m, dtype=np.float64), (bi_v, np.arange(m))),
                    shape=(nbins, m),
                )
                h_acc[vkey] += B @ w_v

            sel_offset = end_sel

    if h_acc is None or eff_width is None:
        covs = {
            f'{branch_name}_{vkey}': np.zeros((nbins, nbins), dtype=np.float64)
            for vkey, _, _, nbins, _ in var_specs
        }
        return branch_name, covs, 0.0

    # Handle multisigma interpolation once on the small (nbins, K) histograms.
    is_multisigma = eff_width in (6, 7)
    if is_multisigma:
        if eff_width == 6:
            sigma_levels_raw = np.array([-1, 1, -2, 2, -3, 3], dtype=np.float64)
            order = np.argsort(sigma_levels_raw)
            sigma_levels = sigma_levels_raw[order]
        else:
            order = None
            sigma_levels = np.linspace(-3.0, 3.0, 7)
        # Deterministic per-branch seed so sharded and full runs match exactly.
        seed = int(hashlib.sha256(branch_name.encode('utf-8')).hexdigest()[:8], 16)
        rng = np.random.default_rng(seed)
        random_sigmas = rng.normal(0.0, 1.0, size=nuniv)
        M = build_multisigma_interp_matrix(sigma_levels, random_sigmas)
    else:
        order = None
        M = None

    covs: Dict[str, np.ndarray] = {}
    std = 0.0
    for vkey, _, _, nbins, cv in var_specs:
        H = h_acc[vkey]
        if is_multisigma:
            H_ord = H[:, order] if order is not None else H
            univ_hist = H_ord @ M
            n_u = nuniv
        else:
            univ_hist = H
            n_u = univ_hist.shape[1]

        diff = univ_hist - cv[:, np.newaxis]
        covs[f'{branch_name}_{vkey}'] = (diff @ diff.T) / n_u
        diff_sum = np.sum(diff, axis=0)
        std = float(np.sqrt((diff_sum @ diff_sum.T) / n_u) / max(n_sel_total, 1))

    elapsed = time.time() - t_start
    dedup_note = f' (dedup {raw_width}->{eff_width})' if raw_width and eff_width < raw_width else f' (width={eff_width})'
    print(f'[systematics] {branch_name}{dedup_note} done in {elapsed:.1f}s', flush=True)

    return branch_name, covs, std


def _worker_star(args):
    return _process_single_branch(*args)


def process_tree_systematics(
    rf_path: str,
    tree_path: str,
    branch_names: Sequence[str],
    sample_data: pd.DataFrame,
    presel_mask: np.ndarray,
    variables: Dict[str, Variable],
    nuniv: int = 1000,
    workers: int = 1,
    chunk_size: Optional[int] = None,
) -> Dict[str, Tuple[Dict[str, np.ndarray], float]]:
    """
    Process a collection of systematic branches from `rf_path[tree_path]` using
    chunked streaming reads, vectorized sparse binning, linear multisigma
    interpolation matrices, periodic-repeat deduplication, and optional
    multiprocessing (`workers > 1`).

    Returns
    -------
    dict[str, tuple[dict[str, np.ndarray], float]]
        Mapping `branch_name -> (covariances_dict, std)`.
    """
    if not branch_names or not variables:
        return {}

    presel_arr = np.asarray(presel_mask, dtype=bool)

    # Precompute bin indices and central-value histograms for every variable.
    var_specs = []
    for vkey, variable in variables.items():
        data = sample_data[vkey].to_numpy()
        bin_edges = np.asarray(list(variable._bin_edges.values())[0], dtype=np.float64)
        nbins = len(bin_edges) - 1
        bin_idx = np.digitize(data, bin_edges) - 1
        valid = (bin_idx >= 0) & (bin_idx < nbins)
        cv = np.bincount(bin_idx[valid], minlength=nbins).astype(np.float64)
        var_specs.append((vkey, bin_idx, valid, nbins, cv))

    # Inspect companion `_sigma` / `_nsigma` branches (for exact repeat detection)
    # and sort branches largest-first for optimal multi-worker load balancing.
    expected_sigma_lens: Dict[str, Optional[int]] = {}
    branch_sizes: Dict[str, int] = {}
    with uproot.open(rf_path) as rf:
        tree = rf[tree_path]
        all_keys = set(tree.keys())
        for bname in branch_names:
            try:
                branch_sizes[bname] = int(tree[bname].compressed_bytes)
            except Exception:
                branch_sizes[bname] = 0
            sig_len = None
            for suffix in ('_sigma', '_nsigma'):
                cand = f'{bname}{suffix}'
                if cand in all_keys and tree.num_entries > 0:
                    try:
                        first_sig = tree[cand].array(entry_stop=1, library='ak')
                        if len(first_sig) > 0:
                            sig_len = int(len(first_sig[0]))
                    except Exception:
                        sig_len = None
                    break
            expected_sigma_lens[bname] = sig_len

    ordered_branches = sorted(
        branch_names,
        key=lambda b: branch_sizes.get(b, 0),
        reverse=True,
    )

    tasks = [
        (
            rf_path,
            tree_path,
            bname,
            var_specs,
            presel_arr,
            nuniv,
            chunk_size,
            expected_sigma_lens.get(bname),
        )
        for bname in ordered_branches
    ]

    results: Dict[str, Tuple[Dict[str, np.ndarray], float]] = {}
    eff_workers = max(1, min(int(workers), len(tasks)))

    if eff_workers == 1:
        for t in tasks:
            bname, covs, std = _process_single_branch(*t)
            results[bname] = (covs, std)
    else:
        ctx = multiprocessing.get_context('spawn')
        with ProcessPoolExecutor(max_workers=eff_workers, mp_context=ctx) as pool:
            futures = [pool.submit(_worker_star, t) for t in tasks]
            for fut in as_completed(futures):
                bname, covs, std = fut.result()
                results[bname] = (covs, std)

    return results


def save_systematics_cache(
    path: str,
    samples: Dict[str, object],
    variables: Optional[Dict[str, Variable]] = None,
    shard: Optional[Tuple[int, int]] = None,
    raw_only: bool = False,
) -> None:
    """
    Save computed (unscaled, raw-exposure) systematic covariance matrices and
    metadata to a compressed `.npz` archive.
    """
    bin_edges_meta: Dict[str, List[float]] = {}
    if variables:
        for vkey, var in variables.items():
            if var._bin_edges:
                edges = list(var._bin_edges.values())[0]
                bin_edges_meta[vkey] = [float(x) for x in edges]

    arrays: Dict[str, np.ndarray] = {}
    samples_meta: Dict[str, dict] = {}

    for sname, sample in samples.items():
        systs_meta: Dict[str, dict] = {}
        for syst_name, syst in sample._systematics.items():
            covs = getattr(syst, '_covariances', None)
            if not covs:
                continue
            is_combined = bool(getattr(syst, '_is_combined', False))
            if raw_only and is_combined:
                continue
            var_keys = []
            for vkey in syst._variables.keys():
                ckey = f'{syst._name}_{vkey}'
                if ckey in covs:
                    var_keys.append(vkey)
                    arrays[f'cov::{sname}::{syst._name}::{vkey}'] = np.asarray(
                        covs[ckey], dtype=np.float64
                    )
                    if vkey not in bin_edges_meta and syst._variables[vkey]._bin_edges:
                        edges = list(syst._variables[vkey]._bin_edges.values())[0]
                        bin_edges_meta[vkey] = [float(x) for x in edges]
            if var_keys:
                systs_meta[syst._name] = {
                    'name': syst._name,
                    'label': syst._label,
                    'std': float(getattr(syst, '_std', 0.0)),
                    'variables': var_keys,
                    'is_combined': is_combined,
                }

        samples_meta[sname] = {
            'exposure_pot': float(sample._exposure_pot),
            'exposure_livetime': float(sample._exposure_livetime),
            'systematics': systs_meta,
        }

    meta = {
        'version': 1,
        'shard': list(shard) if shard is not None else None,
        'raw_only': bool(raw_only),
        'bin_edges': bin_edges_meta,
        'samples': samples_meta,
    }
    arrays['__metadata__'] = np.array(json.dumps(meta))

    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_path, **arrays)


def load_systematics_cache(path: str) -> Tuple[dict, Dict[str, np.ndarray]]:
    """
    Load a systematics `.npz` cache file created by `save_systematics_cache`
    or `merge_systematics_files`.
    """
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data['__metadata__']))
        covs = {k: np.array(data[k], copy=True) for k in data.files if k != '__metadata__'}
    return meta, covs


def merge_systematics_files(input_paths: Sequence[str], output_path: str) -> None:
    """
    Merge multiple sharded systematics `.npz` files into a single consolidated
    cache `.npz` file.
    """
    if not input_paths:
        raise ValueError('No input systematics files provided to merge.')

    merged_bin_edges: Dict[str, List[float]] = {}
    merged_samples: Dict[str, dict] = {}
    merged_arrays: Dict[str, np.ndarray] = {}

    for p in input_paths:
        meta, covs = load_systematics_cache(p)
        for vkey, edges in meta.get('bin_edges', {}).items():
            if vkey in merged_bin_edges:
                if not np.allclose(merged_bin_edges[vkey], edges):
                    raise ValueError(
                        f"Incompatible bin edges for variable '{vkey}' while merging {p}."
                    )
            else:
                merged_bin_edges[vkey] = list(edges)

        for sname, smeta in meta.get('samples', {}).items():
            if sname not in merged_samples:
                merged_samples[sname] = {
                    'exposure_pot': smeta.get('exposure_pot', 0.0),
                    'exposure_livetime': smeta.get('exposure_livetime', 0.0),
                    'systematics': {},
                }
            merged_samples[sname]['systematics'].update(smeta.get('systematics', {}))

        merged_arrays.update(covs)

    merged_meta = {
        'version': 1,
        'shard': None,
        'raw_only': True,
        'bin_edges': merged_bin_edges,
        'samples': merged_samples,
    }
    merged_arrays['__metadata__'] = np.array(json.dumps(merged_meta))

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, **merged_arrays)


class Systematic:
    """
    A class designed to encapsulate the systematic uncertainty on a Sample
    due to a single source of uncertainty.
    """

    def __init__(self, name, handle, label=None):
        self._name = name
        self._label = label
        self._handle = handle
        self._variables = dict()
        self._covariances = dict()
        self._std = 0.0
        self._is_combined = False

    def register_variable(self, variable):
        self._variables[variable._key] = variable

    def process(self, sample, mask, nuniv=1000) -> None:
        if not self._variables:
            self._covariances = dict()
            self._std = 0.0
            return

        if self._handle is not None:
            ak_arr = self._handle.array(library='ak')
            mask_arr = np.asarray(mask, dtype=bool)
            weights_array, _ = _extract_2d_chunk(ak_arr, mask_arr, slice_width=None)
            eff_width = _detect_repeated_width(weights_array)
            if eff_width < weights_array.shape[1]:
                weights_array = np.ascontiguousarray(weights_array[:, :eff_width])

            n_sel = weights_array.shape[0]
            is_multisigma = weights_array.shape[1] in (6, 7)
            if is_multisigma:
                if weights_array.shape[1] == 6:
                    sigma_levels_raw = np.array([-1, 1, -2, 2, -3, 3], dtype=float)
                    order = np.argsort(sigma_levels_raw)
                    sigma_levels = sigma_levels_raw[order]
                    W = weights_array[:, order]
                else:
                    sigma_levels = np.linspace(-3, 3, 7)
                    W = weights_array
                seed = int(hashlib.sha256(self._name.encode('utf-8')).hexdigest()[:8], 16)
                rng = np.random.default_rng(seed)
                random_sigmas = rng.normal(0.0, 1.0, size=nuniv)
                M = build_multisigma_interp_matrix(sigma_levels, random_sigmas)
            else:
                W = weights_array
                M = None

            self._covariances = dict()
            for name, variable in self._variables.items():
                data = sample._data[name].to_numpy()
                bin_edges = np.asarray(list(variable._bin_edges.values())[0], dtype=np.float64)
                nbins = len(bin_edges) - 1
                bin_indices = np.digitize(data, bin_edges) - 1
                valid_indices = (bin_indices >= 0) & (bin_indices < nbins)
                bi_v = bin_indices[valid_indices]

                cv_histogram = np.bincount(bi_v, minlength=nbins).astype(np.float64)
                m = bi_v.shape[0]
                B = sparse.csr_matrix(
                    (np.ones(m, dtype=np.float64), (bi_v, np.arange(m))),
                    shape=(nbins, m),
                )
                H = B @ W[valid_indices, :]
                if is_multisigma:
                    histogram = H @ M
                    n_u = nuniv
                else:
                    histogram = H
                    n_u = histogram.shape[1]

                diff = histogram - cv_histogram[:, np.newaxis]
                self._covariances[f'{self._name}_{name}'] = (diff @ diff.T) / n_u

                diff_sum = np.sum(diff, axis=0)
                self._std = float(np.sqrt((diff_sum @ diff_sum.T) / n_u) / max(n_sel, 1))
        else:
            self._covariances = dict()
            for name, variable in self._variables.items():
                data = sample._data[name].to_numpy()
                bin_edges = np.asarray(list(variable._bin_edges.values())[0], dtype=np.float64)
                nbins = len(bin_edges) - 1
                bin_indices = np.digitize(data, bin_edges) - 1
                valid_indices = (bin_indices >= 0) & (bin_indices < nbins)
                bi_v = bin_indices[valid_indices]

                histogram = np.bincount(bi_v, minlength=nbins).astype(np.float64)
                self._covariances[f'{self._name}_{name}'] = np.diag(histogram)
                total = float(histogram.sum())
                self._std = float(np.sqrt(total) / total) if total > 0 else 0.0

    def get_covariance(self, variable) -> np.ndarray:
        return self._covariances[f'{self._name}_{variable}']

    def set_weight(self, weight):
        for kvar in self._variables.keys():
            ckey = f'{self._name}_{kvar}'
            if ckey in self._covariances:
                self._covariances[ckey] = self._covariances[ckey] * (weight ** 2)

    @staticmethod
    def combine(systematics, name, label) -> 'Systematic':
        new_systematic = Systematic(name, None, label)
        new_systematic._is_combined = True
        new_systematic._variables = dict(systematics[0]._variables)
        new_systematic._covariances = dict()
        for kvar in new_systematic._variables.keys():
            if any(kvar not in sys._variables.keys() for sys in systematics):
                msg = f'Variable {kvar} not found in all Systematic objects.'
                raise ValueError(msg)
            new_systematic._covariances[f'{name}_{kvar}'] = np.sum(
                [sys._covariances[f'{sys._name}_{kvar}'] for sys in systematics],
                axis=0,
            )
            new_systematic._std = float(np.sqrt(np.sum([sys._std ** 2 for sys in systematics])))

        return new_systematic

    @staticmethod
    def transform_as(cov, param):
        if np.isscalar(param):
            return cov * param ** 2
        else:
            A = np.sum(param)
            y = param.reshape(-1, 1)
            delta = np.eye(len(y))
            jacobian = (delta * A - y) / A ** 2
            return jacobian @ cov @ jacobian.T

    def __repr__(self):
        s = f'--Systematic({self._name}, {self._label})--'
        s += f'\n\tFractional uncertainty: {self._std:.2%}'
        return s

    @property
    def name(self):
        return self._name

    @property
    def label(self):
        return self._label

    @property
    def std(self):
        return self._std
