#!/usr/bin/env python3
"""
Submit and finalize spineplot (systematics + plotting) batch jobs on FermiGrid.

Mirrors the workflow and conventions of `batch/medulla.py`:
  - Uses `safe_copy` / `safe_write_text` for dCache-safe staging to /pnfs
  - Reuses `_submit_jobsub_once` and `check_git_branch` from `batch/utilities.py`
  - Supports both single-job end-to-end runs (`--njobs 1`) and N-way sharded
    parallel systematics runs (`--njobs N`) with fast local `--finalize`
    merging and plotting.
"""
from argparse import ArgumentParser
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
from typing import Optional

from utilities import (
    _ERROR,
    _INFO,
    _submit_jobsub_once,
    check_git_branch,
    safe_copy,
    safe_write_text,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
SPINEPLOT_DIR = REPO_ROOT / 'spineplot'
DEFAULT_SINGULARITY_IMAGE = '/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-wn-sl7:latest'


def create_spineplot_tarball(spineplot_dir: Path, dst_tar: Path) -> None:
    """
    Create a compressed tarball of `spineplot/` excluding large data files
    (`root_files/`, `*.root`, `*.png`, `__pycache__/`, `.git/`).
    """
    exclude_dirs = {'root_files', '__pycache__', '.git', '.pytest_cache'}
    exclude_suffixes = {'.root', '.png', '.pdf', '.npz', '.pyc'}

    def _filter(tarinfo: tarfile.TarInfo):
        parts = Path(tarinfo.name).parts
        if any(p in exclude_dirs for p in parts):
            return None
        if Path(tarinfo.name).suffix in exclude_suffixes:
            return None
        return tarinfo

    with tempfile.NamedTemporaryFile(suffix='.tar.gz', delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        with tarfile.open(tmp_path, 'w:gz') as tf:
            for item in sorted(spineplot_dir.iterdir()):
                if item.name in exclude_dirs:
                    continue
                tf.add(item, arcname=item.name, filter=_filter)
        safe_copy(tmp_path, dst_tar)
    finally:
        tmp_path.unlink(missing_ok=True)


def estimate_disk_gb(input_path: Path, minimum_gb: int = 15) -> int:
    """
    Estimate a safe scratch disk request in GB based on the input ROOT
    file size (if accessible locally/via NFS), with room for Python venv
    and outputs.
    """
    try:
        size_bytes = input_path.stat().st_size
        size_gb = size_bytes / (1024 ** 3)
        return max(minimum_gb, int(math.ceil(size_gb * 2.5)) + 5)
    except OSError:
        return max(minimum_gb, 25)


def build_jobsub_command(
    project_dir: Path,
    input_file: Path,
    experiment: str = 'sbnd',
    njobs: int = 1,
    workers: int = 1,
    cpu: int = 1,
    memory: int = 4000,
    disk: Optional[int] = None,
    lifetime: str = '2h',
    tag: Optional[str] = None,
    use_local: bool = True,
    venv_tar: Optional[str] = None,
    chunk_size: Optional[int] = None,
    all_variables: bool = False,
    all_systematics: bool = False,
    force: bool = False,
    singularity_image: str = DEFAULT_SINGULARITY_IMAGE,
) -> list:
    """Build the full `jobsub_submit` command list for a spineplot submission."""
    eff_disk = disk if disk is not None else estimate_disk_gb(input_file)
    eff_cpu = max(int(cpu), int(workers))

    cmd = [
        'jobsub_submit',
        '-G', experiment,
        '-N', str(njobs),
        f'--memory={memory}MB',
        f'--disk={eff_disk}GB',
        f'--expected-lifetime={lifetime}',
        '--resource-provides=usage_model=DEDICATED,OPPORTUNISTIC',
        '--site=FermiGrid',
        "--append_condor_requirements='(TARGET.HAS_Singularity==true)'",
        f'--singularity-image={singularity_image}',
    ]
    if eff_cpu > 1:
        cmd.append(f'--cpu={eff_cpu}')

    submit_script = Path(__file__).resolve().parent / 'submit_spineplot.sh'
    cmd.extend([
        f'file://{submit_script}',
        '--',
        f'--project={project_dir.resolve()}',
        f'--input={input_file.resolve()}',
        f'--experiment={experiment}',
        f'--njobs={njobs}',
        f'--workers={workers}',
    ])
    if use_local:
        cmd.append('--use-local')
    elif tag:
        cmd.append(f'--tag={tag}')
    if venv_tar:
        cmd.append(f'--venv-tar={venv_tar}')
    if chunk_size is not None:
        cmd.append(f'--chunk-size={chunk_size}')
    if all_variables:
        cmd.append('--all-variables')
    if all_systematics:
        cmd.append('--all-systematics')
    if force:
        cmd.append('--force')

    return cmd


def stage_project(
    project_dir: Path,
    config_path: Path,
    input_file: Path,
    njobs: int,
    use_local: bool,
    tag: Optional[str],
    spineplot_dir: Path = SPINEPLOT_DIR,
) -> None:
    """Stage config, optional local spineplot tarball, and metadata to project_dir."""
    if not config_path.exists():
        raise FileNotFoundError(f"Configuration file does not exist: {config_path}")

    project_dir.mkdir(parents=True, exist_ok=True)
    (project_dir / 'output').mkdir(parents=True, exist_ok=True)

    # Copy config to project directory (dCache-safe).
    dst_cfg = project_dir / 'spineplot_config.toml'
    dst_cfg.unlink(missing_ok=True)
    safe_copy(config_path, dst_cfg)
    print(f"{_INFO} -- Staged config to {dst_cfg}")

    if use_local:
        dst_tar = project_dir / 'spineplot_bundle.tar.gz'
        dst_tar.unlink(missing_ok=True)
        create_spineplot_tarball(spineplot_dir, dst_tar)
        print(f"{_INFO} -- Staged local spineplot tarball to {dst_tar}")

    meta = {
        'config': str(config_path.resolve()),
        'input': str(input_file.resolve()),
        'njobs': int(njobs),
        'use_local': bool(use_local),
        'tag': tag,
    }
    safe_write_text(project_dir / 'spineplot_meta.json', json.dumps(meta, indent=2) + '\n')


def finalize_project(
    project_dir: Path,
    config_path: Optional[Path] = None,
    input_file: Optional[Path] = None,
    output_dir: Optional[Path] = None,
    cache_out: Optional[Path] = None,
    skip_plot: bool = False,
) -> bool:
    """
    Collect outputs from `$PROJECT/output/`, merge sharded systematics `.npz`
    files if `njobs > 1`, and run local plotting from the cached systematics.
    """
    meta_path = project_dir / 'spineplot_meta.json'
    meta = {}
    if meta_path.exists():
        with tempfile.NamedTemporaryFile(suffix='.json', delete=False) as tmp:
            tmp_meta = Path(tmp.name)
        try:
            safe_copy(meta_path, tmp_meta)
            meta = json.loads(tmp_meta.read_text())
        finally:
            tmp_meta.unlink(missing_ok=True)

    njobs = int(meta.get('njobs', 1))
    eff_config = config_path or (Path(meta['config']) if 'config' in meta else project_dir / 'spineplot_config.toml')
    eff_input = input_file or (Path(meta['input']) if 'input' in meta else None)
    out_root = project_dir / 'output'

    if njobs > 1:
        expected = [out_root / f'systematics_shard_{i:04d}.npz' for i in range(njobs)]
        missing = [p.name for p in expected if not p.exists() or p.stat().st_size == 0]
        if missing:
            print(f"{_ERROR} -- Missing {len(missing)}/{njobs} shard(s) in {out_root}: {', '.join(missing[:10])}")
            return False

        print(f"{_INFO} -- Found all {njobs}/{njobs} systematics shard(s). Copying locally to merge...")
        local_merged = cache_out or (Path.cwd() / f'{project_dir.name}_systematics.npz')
        with tempfile.TemporaryDirectory() as tmpdir:
            local_shards = []
            for p in expected:
                dst = Path(tmpdir) / p.name
                safe_copy(p, dst)
                local_shards.append(str(dst))

            # Merge via spineplot.py --merge-systematics
            merge_cmd = [
                sys.executable,
                str(SPINEPLOT_DIR / 'spineplot.py'),
                '--merge-systematics', *local_shards,
                '--save-systematics', str(local_merged),
            ]
            subprocess.run(merge_cmd, check=True)

        # Also persist merged cache back to project output directory.
        merged_remote = out_root / 'systematics_merged.npz'
        merged_remote.unlink(missing_ok=True)
        safe_copy(local_merged, merged_remote)
        print(f"{_INFO} -- Merged systematics cache saved to {local_merged} (and {merged_remote})")

        if not skip_plot:
            if eff_input is None:
                print(f"{_ERROR} -- Cannot plot without --input ROOT file path.")
                return False
            plot_cmd = [
                sys.executable,
                str(SPINEPLOT_DIR / 'spineplot.py'),
                '--config', str(eff_config),
                '--input', str(eff_input),
                '--load-systematics', str(local_merged),
            ]
            if output_dir is not None:
                plot_cmd.extend(['--output-dir', str(output_dir)])
            print(f"{_INFO} -- Rendering plots from merged systematics cache...")
            subprocess.run(plot_cmd, check=True, cwd=str(SPINEPLOT_DIR))
        return True
    else:
        sys_npz = out_root / 'systematics.npz'
        figs_tar = out_root / 'figures.tar.gz'
        if not sys_npz.exists() and not figs_tar.exists():
            print(f"{_ERROR} -- No completed outputs found in {out_root}.")
            return False

        if sys_npz.exists():
            local_sys = cache_out or (Path.cwd() / f'{project_dir.name}_systematics.npz')
            safe_copy(sys_npz, local_sys)
            print(f"{_INFO} -- Copied systematics cache to {local_sys}")

        if figs_tar.exists() and output_dir is not None:
            output_dir.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(suffix='.tar.gz', delete=False) as tmp:
                tmp_tar = Path(tmp.name)
            try:
                safe_copy(figs_tar, tmp_tar)
                with tarfile.open(tmp_tar, 'r:gz') as tf:
                    tf.extractall(path=output_dir)
                print(f"{_INFO} -- Extracted figures to {output_dir}")
            finally:
                tmp_tar.unlink(missing_ok=True)
        elif figs_tar.exists():
            print(f"{_INFO} -- Figures archive ready at {figs_tar} (pass --output-dir to extract).")
        return True


def main():
    p = ArgumentParser(
        description='Submit and finalize spineplot (systematics + plotting) jobs on FermiGrid.'
    )
    p.add_argument(
        '--project-dir', '-p', type=str, required=True,
        help='Staging and output directory on /pnfs for this spineplot run.'
    )
    p.add_argument(
        '--config', '-c', type=str, default=None,
        help='Path to the spineplot TOML configuration file.'
    )
    p.add_argument(
        '--input', '-i', type=str, default=None,
        help='Path to the input ROOT file (typically on /pnfs).'
    )
    p.add_argument(
        '--experiment', '-e', type=str, default='sbnd', choices=['sbnd', 'icarus'],
        help='Experiment name (default: sbnd).'
    )
    p.add_argument(
        '--njobs', '-n', type=int, default=1,
        help='Number of grid jobs. 1 = full end-to-end job; >1 = shard systematic branches across N parallel jobs.'
    )
    p.add_argument(
        '--workers', '-w', type=int, default=1,
        help='Parallel worker processes inside each grid job (default: 1).'
    )
    p.add_argument(
        '--cpu', type=int, default=1,
        help='Number of CPUs to request per grid job (default: 1; automatically raised to --workers if smaller).'
    )
    p.add_argument(
        '--memory', '-m', type=int, default=4000,
        help='Memory per job in MB (default: 4000).'
    )
    p.add_argument(
        '--disk', '-d', type=int, default=None,
        help='Scratch disk per job in GB (default: auto-sized from input ROOT file size).'
    )
    p.add_argument(
        '--lifetime', '-f', type=str, default='2h',
        help="Expected job lifetime (e.g., '2h', '4h') (default: '2h')."
    )
    p.add_argument(
        '--tag', type=str, default=None,
        help='Git ref to checkout on grid nodes instead of staging local spineplot/.'
    )
    p.add_argument(
        '--use-local', action='store_true', default=False,
        help='Stage the local spineplot/ directory as a tarball (default when --tag is not given).'
    )
    p.add_argument(
        '--venv-tar', type=str, default=None,
        help='Optional path to a pre-packed Python venv tarball on /pnfs (skips pip install on workers).'
    )
    p.add_argument(
        '--chunk-size', type=int, default=None,
        help='Optional streaming entry chunk size passed to spineplot.py.'
    )
    p.add_argument(
        '--all-variables', action='store_true',
        help='Compute systematics for all valid configured variables.'
    )
    p.add_argument(
        '--all-systematics', action='store_true',
        help='Compute all raw systematic branches.'
    )
    p.add_argument(
        '--singularity-image', type=str, default=DEFAULT_SINGULARITY_IMAGE,
        help=f'Singularity image for worker nodes (default: {DEFAULT_SINGULARITY_IMAGE}).'
    )
    p.add_argument(
        '--force', action='store_true',
        help='Overwrite pre-existing outputs at the destination.'
    )
    p.add_argument(
        '--dry-run', action='store_true',
        help='Print the staging plan and jobsub_submit command without submitting.'
    )
    p.add_argument(
        '--yes', '-y', action='store_true',
        help='Skip interactive confirmation prompt before submitting.'
    )
    p.add_argument(
        '--finalize', action='store_true',
        help='Collect outputs from --project-dir, merge sharded systematics, and plot locally.'
    )
    p.add_argument(
        '--output-dir', '-o', type=str, default=None,
        help='Local output directory for figures during --finalize.'
    )
    p.add_argument(
        '--cache-out', type=str, default=None,
        help='Local path for the merged/copied systematics .npz cache during --finalize.'
    )
    p.add_argument(
        '--skip-plot', action='store_true',
        help='During --finalize, only merge/copy the systematics cache without plotting.'
    )

    args = p.parse_args()
    project_dir = Path(args.project_dir)

    if args.finalize:
        ok = finalize_project(
            project_dir=project_dir,
            config_path=Path(args.config) if args.config else None,
            input_file=Path(args.input) if args.input else None,
            output_dir=Path(args.output_dir) if args.output_dir else None,
            cache_out=Path(args.cache_out) if args.cache_out else None,
            skip_plot=args.skip_plot,
        )
        sys.exit(0 if ok else 1)

    if not args.config or not args.input:
        p.error('--config and --input are required unless --finalize is set.')
    if args.njobs < 1:
        p.error('--njobs must be >= 1.')

    use_local = args.use_local or (args.tag is None)
    if not use_local and args.tag:
        if not check_git_branch(args.tag):
            p.error(f"Tag/branch '{args.tag}' does not exist in the medulla repository.")

    config_path = Path(args.config)
    input_file = Path(args.input)

    cmd = build_jobsub_command(
        project_dir=project_dir,
        input_file=input_file,
        experiment=args.experiment,
        njobs=args.njobs,
        workers=args.workers,
        cpu=args.cpu,
        memory=args.memory,
        disk=args.disk,
        lifetime=args.lifetime,
        tag=args.tag,
        use_local=use_local,
        venv_tar=args.venv_tar,
        chunk_size=args.chunk_size,
        all_variables=args.all_variables,
        all_systematics=args.all_systematics,
        force=args.force,
        singularity_image=args.singularity_image,
    )

    if args.dry_run:
        print(f"{_INFO} -- [DRY RUN] Would stage config ({config_path}) to {project_dir}")
        if use_local:
            print(f"{_INFO} -- [DRY RUN] Would stage local spineplot tarball to {project_dir / 'spineplot_bundle.tar.gz'}")
        print(f"{_INFO} -- [DRY RUN] Command:\n  {' '.join(cmd)}")
        return

    stage_project(
        project_dir=project_dir,
        config_path=config_path,
        input_file=input_file,
        njobs=args.njobs,
        use_local=use_local,
        tag=args.tag,
    )

    print(f"{_INFO} -- Launching {args.njobs} spineplot job(s) with command:\n  {' '.join(cmd)}")
    if not args.yes:
        resp = input("Confirm job launch? [Y/N] ")
        if resp.strip().lower() != 'y':
            print(f"{_INFO} -- User aborted job launch.")
            return

    ok = _submit_jobsub_once(cmd, args.njobs, confirm=True, verbose=False)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
