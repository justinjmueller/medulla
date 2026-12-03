"""Unit tests for batch/spineplot_batch.py."""
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
import pytest

BATCH_DIR = Path(__file__).resolve().parent
if str(BATCH_DIR) not in sys.path:
    sys.path.insert(0, str(BATCH_DIR))

import spineplot_batch as sb


def test_create_spineplot_tarball_excludes_large_artifacts(tmp_path):
    fake_sp = tmp_path / 'spineplot'
    (fake_sp / 'configurations' / 'common').mkdir(parents=True)
    (fake_sp / 'root_files').mkdir()
    (fake_sp / '__pycache__').mkdir()

    (fake_sp / 'spineplot.py').write_text('# main')
    (fake_sp / 'configurations' / 'common' / 'samples.toml').write_text('[samples]\n')
    (fake_sp / 'root_files' / 'huge.root').write_bytes(b'0' * 1024)
    (fake_sp / '__pycache__' / 'x.pyc').write_bytes(b'123')
    (fake_sp / 'plot.png').write_bytes(b'PNG')

    dst = tmp_path / 'bundle.tar.gz'
    sb.create_spineplot_tarball(fake_sp, dst)

    with tarfile.open(dst, 'r:gz') as tf:
        names = set(tf.getnames())

    assert 'spineplot.py' in names
    assert 'configurations/common/samples.toml' in names
    assert not any('root_files' in n for n in names)
    assert not any('__pycache__' in n for n in names)
    assert not any(n.endswith('.png') for n in names)


def test_estimate_disk_gb(tmp_path):
    small = tmp_path / 'small.root'
    small.write_bytes(b'x' * 100)
    assert sb.estimate_disk_gb(small) == 15
    assert sb.estimate_disk_gb(tmp_path / 'nonexistent.root') == 25


def test_build_jobsub_command_sharded_and_single(tmp_path):
    proj = tmp_path / 'proj'
    inp = tmp_path / 'in.root'
    inp.write_bytes(b'x' * 10)

    cmd_single = sb.build_jobsub_command(
        project_dir=proj,
        input_file=inp,
        experiment='sbnd',
        njobs=1,
        workers=1,
        memory=4000,
        lifetime='2h',
        use_local=True,
    )
    assert '-G' in cmd_single and cmd_single[cmd_single.index('-G') + 1] == 'sbnd'
    assert '-N' in cmd_single and cmd_single[cmd_single.index('-N') + 1] == '1'
    assert '--use-local' in cmd_single
    assert '--njobs=1' in cmd_single
    assert not any(c.startswith('--cpu=') for c in cmd_single)

    cmd_sharded = sb.build_jobsub_command(
        project_dir=proj,
        input_file=inp,
        experiment='icarus',
        njobs=8,
        workers=2,
        cpu=1,
        memory=6000,
        disk=40,
        lifetime='3h',
        tag='develop',
        use_local=False,
        venv_tar='/pnfs/icarus/venv.tar.gz',
        force=True,
    )
    assert cmd_sharded[cmd_sharded.index('-N') + 1] == '8'
    assert '--cpu=2' in cmd_sharded
    assert '--disk=40GB' in cmd_sharded
    assert '--tag=develop' in cmd_sharded
    assert '--venv-tar=/pnfs/icarus/venv.tar.gz' in cmd_sharded
    assert '--force' in cmd_sharded


def test_stage_and_finalize_missing_and_complete_shards(tmp_path):
    proj = tmp_path / 'proj'
    cfg = tmp_path / 'cfg.toml'
    cfg.write_text('[output]\npath = "out"\n')
    inp = tmp_path / 'in.root'
    inp.write_bytes(b'x')

    fake_sp = tmp_path / 'fake_sp'
    fake_sp.mkdir()
    (fake_sp / 'spineplot.py').write_text('# stub')

    sb.stage_project(
        project_dir=proj,
        config_path=cfg,
        input_file=inp,
        njobs=2,
        use_local=True,
        tag=None,
        spineplot_dir=fake_sp,
    )

    assert (proj / 'spineplot_config.toml').exists()
    assert (proj / 'spineplot_bundle.tar.gz').exists()
    assert (proj / 'spineplot_meta.json').exists()

    # Finalize fails cleanly when shards are missing
    assert sb.finalize_project(proj, skip_plot=True) is False

    # Write 2 synthetic shards and finalize
    for i in range(2):
        meta = {
            'version': 1,
            'shard': [i, 2],
            'raw_only': True,
            'bin_edges': {'v': [0.0, 1.0, 2.0]},
            'samples': {
                'mc': {
                    'exposure_pot': 1e20,
                    'exposure_livetime': 1.0,
                    'systematics': {
                        f'syst_{i}': {
                            'name': f'syst_{i}',
                            'label': None,
                            'std': 0.05,
                            'variables': ['v'],
                            'is_combined': False,
                        }
                    },
                }
            },
        }
        np.savez_compressed(
            proj / 'output' / f'systematics_shard_{i:04d}.npz',
            **{
                '__metadata__': np.array(json.dumps(meta)),
                f'cov::mc::syst_{i}::v': np.eye(2) * (i + 1),
            },
        )

    cache_out = tmp_path / 'merged_local.npz'
    assert sb.finalize_project(proj, cache_out=cache_out, skip_plot=True) is True
    assert cache_out.exists()
    assert (proj / 'output' / 'systematics_merged.npz').exists()

    with np.load(cache_out, allow_pickle=False) as d:
        assert 'cov::mc::syst_0::v' in d
        assert 'cov::mc::syst_1::v' in d
