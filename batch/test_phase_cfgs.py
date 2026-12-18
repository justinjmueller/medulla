"""
utilities.make_phase1_cfg / make_phase2_cfg were pulled out of
run_variation_phase1_interactive and launch_variation_phase2_jobsub (2026-11-17)
so scripts/regression/run_chain.py reuses the production logic. These tests pin
the behaviour of the old inline code; they also run on the real main TOML.
"""
from pathlib import Path

import toml

import utilities

REPO = Path(__file__).resolve().parent.parent
MAIN_TOML = REPO / 'systematics' / 'toml' / 'NuMI_nue_gundam.toml'

SMALL = """
[input]
path = '/exp/x/merged.root'
[output]
path = '/exp/x/out.root'
[variations]
keys = ['a', 'cv']
splines_file = '/old/splines.root'
splines_file_nue = '/old/splines_nue.root'
[[tree]]
origin = 'events/N/all'
action = 'copy'
[[tree]]
origin = 'events/N/selected'
action = 'add_weights'
table_types = ['multisim', 'variation']
[[sys]]
name = 'a'
type = 'variation'
"""


def write(tmp_path, text=SMALL):
    p = tmp_path / 'var.toml'
    p.write_text(text)
    return p


def test_phase1(tmp_path):
    cfg = utilities.make_phase1_cfg(write(tmp_path), 'in.root')
    assert cfg['input']['path'] == 'in.root'
    assert cfg['output']['path'] == 'variation_splines.root'
    assert 'tree' not in cfg
    assert 'splines_file' not in cfg['variations'] and 'splines_file_nue' not in cfg['variations']
    assert cfg['sys'] == [{'name': 'a', 'type': 'variation'}]
    assert utilities.make_phase1_cfg(write(tmp_path), 'in.root', 'o.root')['output']['path'] == 'o.root'


def test_phase2_grid_defaults(tmp_path):
    cfg, nue_src = utilities.make_phase2_cfg(write(tmp_path))
    assert cfg['input']['path'] == '__INPUT_FILE__'
    assert cfg['output']['path'] == 'output_varsys.root'
    assert cfg['variations']['splines_file'] == '__SPLINES_FILE__'
    assert cfg['variations']['splines_file_nue'] == '__SPLINES_FILE_NUE__'
    assert nue_src == Path('/old/splines_nue.root')
    assert cfg['tree'] == [{'origin': 'events/N/selected', 'action': 'add_detsys_weights',
                            'table_types': ['variation'], 'write_tree': False}]


def test_phase2_no_nue_and_explicit_paths(tmp_path):
    text = SMALL.replace("splines_file_nue = '/old/splines_nue.root'\n", '')
    cfg, nue_src = utilities.make_phase2_cfg(write(tmp_path, text), input_path='i.root',
                                             output_path='o.root', splines='s.root')
    assert nue_src is None and 'splines_file_nue' not in cfg['variations']
    assert (cfg['input']['path'], cfg['output']['path'], cfg['variations']['splines_file']) == \
        ('i.root', 'o.root', 's.root')


def test_real_main_toml():
    p1 = utilities.make_phase1_cfg(MAIN_TOML, 'merged_stage0.root')
    p2, nue_src = utilities.make_phase2_cfg(MAIN_TOML)
    raw = toml.load(MAIN_TOML)
    assert p1['variations']['keys'] == raw['variations']['keys']
    assert len(p1['sys']) == len(raw['sys']) == len(p2['sys'])
    assert all(t['action'] == 'add_detsys_weights' for t in p2['tree'])
    n_weights = sum(t.get('action') == 'add_weights' for t in raw['tree'])
    assert len(p2['tree']) == n_weights > 0
    assert nue_src == Path(raw['variations']['splines_file_nue'])
