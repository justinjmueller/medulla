import re
from typing import Dict, Optional, Set, Tuple

import numpy as np
import pandas as pd
import uproot

from systematic import Systematic, process_tree_systematics


class Sample:
    """
    A class designed to encapsulate the data for a single sample and
    all associated functionality and metadata.
    """

    def __init__(
        self,
        name,
        rf,
        category_branch,
        key,
        exposure_type,
        trees,
        fillna=None,
        systematics=None,
        override_exposure=None,
        precompute=None,
        presel=None,
        override_category=None,
        print_sys=False,
        rf_path=None,
    ) -> None:
        self._name = name
        self._key = key
        self._rf_path = str(rf_path) if rf_path is not None else None
        self._exposure_type = exposure_type
        self._file_handle = rf[f'events/{key}']
        self._exposure_pot = self._file_handle['POT'].to_numpy()[0][0]
        self._exposure_livetime = self._file_handle['Livetime'].to_numpy()[0][0]
        self._category_branch = category_branch
        self._print_sys = print_sys

        if override_exposure is not None:
            self.override_exposure(override_exposure, exposure_type)

        self._data = pd.concat([self._file_handle[tree].arrays(library='pd') for tree in trees])
        n_orig = len(self._data)
        if self._category_branch not in self._data.columns:
            raise ValueError(
                f'Category branch `{self._category_branch}` not found in sample `{self._name}`.'
            )
        if override_category is not None:
            self._data[self._category_branch] = override_category

        if precompute is not None:
            for k, v in precompute.items():
                self._data[k] = self._data.eval(v)

        if presel is not None:
            self._presel_mask = self._data.eval(presel).to_numpy(dtype=bool)
            self._data = self._data[self._presel_mask]
        else:
            self._presel_mask = np.ones(n_orig, dtype=bool)

        # Check category branch for NaNs
        if np.isnan(self._data[self._category_branch]).any():
            nanmask = self._data[self._category_branch].isna()

            if fillna is not None:
                print(
                    f'Filling NaN category in Sample `{self._name}`'
                    f' with `{fillna}`. You asked for this behavior!'
                )
                self._data.loc[nanmask, self._category_branch] = fillna
            else:
                occurrences = len(self._data[nanmask])
                print(
                    f'Found NaN category in Sample `{self._name}` with'
                    f' {occurrences} occurrence(s). Masking NaNs...\n'
                    f' [!!!] Please note that this automatic behavior'
                    f' may lead to issues with systematics!'
                )
                keep_non_nan = ~nanmask.to_numpy(dtype=bool)
                kept_indices = np.flatnonzero(self._presel_mask)
                self._presel_mask[kept_indices[~keep_non_nan]] = False
                self._data = self._data[keep_non_nan]

        # Initialize the systematics dictionary and tree mapping for the sample.
        self._systematics = dict()
        self._sys_trees: Dict[str, list] = dict()

        if systematics is not None:
            for sys_tree in systematics:
                systs = [
                    k
                    for k in self._file_handle[sys_tree].keys()
                    if k not in ('Run', 'Subrun', 'Evt')
                    and not k.endswith('_sigma')
                    and not k.endswith('_nsigma')
                ]
                self._sys_trees[sys_tree] = systs
                self._systematics.update(
                    {syst: Systematic(syst, self._file_handle[sys_tree][syst]) for syst in systs}
                )

        # Statistical uncertainty is always available for every sample.
        stat_name = f'{self._name}_statistical'
        self._systematics[stat_name] = Systematic(stat_name, None)

    def override_exposure(self, exposure, exposure_type='pot') -> None:
        if exposure_type == 'pot':
            self._exposure_pot = exposure
        else:
            self._exposure_livetime = exposure

    def set_weight(self, target=None) -> None:
        if target is None:
            scale = 1.0
        elif self._exposure_type == 'pot':
            scale = target._exposure_pot / self._exposure_pot
        else:
            scale = target._exposure_livetime / self._exposure_livetime

        print(f"Setting weight for {self._name} to {scale:.2e}")
        self._data['weight'] = scale
        for syst in self._systematics.values():
            syst.set_weight(scale)

    def get_data(self, variables, with_mask=None):
        data = {}
        weights = {}
        if with_mask is not None:
            mask = self._data.eval(with_mask).to_numpy(dtype=bool)
        else:
            mask = np.ones(len(self._data), dtype=bool)
        for category in np.unique(self._data[self._category_branch]):
            if np.isnan(category):
                occurrences = len(self._data[self._data[self._category_branch].isna()])
                print(
                    f'Found NaN category in {self._name} ({occurrences} occurrences). Masking NaNs...'
                )
                continue
            data[int(category)] = list()
            cat_mask = (self._data[self._category_branch] == category) & mask
            for v in variables:
                data[int(category)].append(self._data[cat_mask][v])
            if 'weight' in self._data.columns:
                weights[int(category)] = self._data[cat_mask]['weight']
            else:
                weights[int(category)] = None
        return data, weights

    def process_systematics(
        self,
        recipes,
        required_systematics: Optional[Set[str]] = None,
        workers: int = 1,
        chunk_size: Optional[int] = None,
        shard: Optional[Tuple[int, int]] = None,
        cached_data: Optional[Tuple[dict, Dict[str, np.ndarray]]] = None,
        skip_recipes: bool = False,
    ) -> None:
        """
        Process raw systematic uncertainties (or restore them from cache) and
        combine them according to `recipes`.
        """
        stat_name = f'{self._name}_statistical'

        if cached_data is not None:
            sample_meta, cov_arrays = cached_data
            systs_meta = sample_meta.get('systematics', {})
            for syst_name, smeta in systs_meta.items():
                if smeta.get('is_combined', False):
                    continue
                if syst_name not in self._systematics:
                    continue
                syst = self._systematics[syst_name]
                syst._covariances = {}
                for vkey in smeta.get('variables', []):
                    ckey = f'cov::{self._name}::{syst_name}::{vkey}'
                    if ckey in cov_arrays:
                        syst._covariances[f'{syst._name}_{vkey}'] = cov_arrays[ckey].copy()
                syst._std = float(smeta.get('std', 0.0))

            # Ensure statistical uncertainty is always populated (instant to compute).
            stat_syst = self._systematics.get(stat_name)
            if stat_syst is not None and not stat_syst._covariances:
                stat_syst.process(self, self._presel_mask)
        else:
            # Build ordered list of (tree_name, branch_name) pairs to compute.
            all_tree_branches = []
            for sys_tree, systs in self._sys_trees.items():
                for bname in systs:
                    if required_systematics is not None and bname not in required_systematics:
                        continue
                    all_tree_branches.append((sys_tree, bname))

            if shard is not None:
                shard_idx, num_shards = shard
                all_tree_branches = [
                    pair for i, pair in enumerate(all_tree_branches) if i % num_shards == shard_idx
                ]

            by_tree: Dict[str, list] = {}
            for sys_tree, bname in all_tree_branches:
                by_tree.setdefault(sys_tree, []).append(bname)

            for sys_tree, bnames in by_tree.items():
                if not bnames:
                    continue
                registered_vars = self._systematics[bnames[0]]._variables
                if not registered_vars:
                    continue
                if self._rf_path is not None:
                    tree_path = f'events/{self._key}/{sys_tree}'
                    res = process_tree_systematics(
                        rf_path=self._rf_path,
                        tree_path=tree_path,
                        branch_names=bnames,
                        sample_data=self._data,
                        presel_mask=self._presel_mask,
                        variables=registered_vars,
                        workers=workers,
                        chunk_size=chunk_size,
                    )
                    for bname, (covs, std) in res.items():
                        self._systematics[bname]._covariances = covs
                        self._systematics[bname]._std = std
                else:
                    for bname in bnames:
                        self._systematics[bname].process(self, self._presel_mask)

            # Statistical uncertainty (instant; compute on full run or shard 0).
            run_stat = (shard is None or shard[0] == 0) and (
                required_systematics is None or stat_name in required_systematics
            )
            if run_stat and stat_name in self._systematics:
                self._systematics[stat_name].process(self, self._presel_mask)

        if skip_recipes or shard is not None:
            return

        # Combine systematics according to configured recipes.
        exclude = ['_nsigma', '_sigma']
        exclude_pat = '|'.join(re.escape(x) for x in exclude)
        for recipe in recipes:
            pattern = recipe['pattern']
            regxp = re.compile(rf'^(?!.*(?:{exclude_pat})).*{pattern}.*$')
            systematics = [
                syst
                for k, syst in self._systematics.items()
                if regxp.match(k) and syst._covariances
            ]

            if len(systematics) == 0:
                continue

            syst = Systematic.combine(systematics, recipe['name'], recipe.get('label', None))
            self._systematics[syst._name] = syst

        if self._print_sys:
            for _, syst in self._systematics.items():
                print(syst)

    def register_variable(self, variable, categories, register_systematics: bool = True) -> None:
        variable.check_data(categories, self._name, self)
        if register_systematics and variable._validity_check.get(self._name, False):
            for syst in self._systematics.values():
                syst.register_variable(variable)

    def __str__(self) -> str:
        res = f'{"Sample:":<15}{self._name}'
        res += f'\n{"POT:":<15}{self._exposure_pot:.2e}'
        res += f'\n{"Livetime:":<15}{self._exposure_livetime:.2e}'
        return res

    def evaluate_formula(self, formula) -> pd.Series:
        return self._data.eval(formula)
