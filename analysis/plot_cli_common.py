#!/usr/bin/env python3
"""
Shared pieces for the per-family plotting CLIs (selection, systematic, n-1).

Each family CLI supplies only a default list of figure/variable names and a one
line description; everything else - argument parsing, the --dry-run report, and
the save loop - lives here. These CLIs are the command-line equivalents of the
hardcoded make*Plots.py scripts: same TOML, same `run_interactively`, same
plot_<name>.png/.pkl output, but TOML/input/output/figures are arguments so the
same TOML can be run many ways (different figure subsets, different inputs)
without editing the script. The originals are left untouched (CLAUDE.md rule 9).

Heavy imports (matplotlib, ROOT, spineplot) are deferred into run_figures so
that --dry-run, --help and the unit tests work without ROOT. A plot variant is
selected by (TOML, figure-name subset): run_interactively takes a figure name
and the TOML defines each figure's tree and category `groups`, so there is no
separate --tree/--groups flag.
"""
import argparse
import math
import os
import re
import sys
from pathlib import Path

SPINEPLOT = str(Path(__file__).resolve().parent.parent / 'spineplot')


def build_parser(description, default_figures, with_sys_set=False):
    p = argparse.ArgumentParser(description=description,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--toml', required=True, help='Analysis TOML with the figures/variables.')
    p.add_argument('--input', required=True, help='Input ROOT file.')
    p.add_argument('--output-dir', required=True,
                   help='Directory for the png/pkl files (created if missing).')
    p.add_argument('--figures', nargs='+', default=list(default_figures),
                   help='Figure/variable names to make (default: the full family list).')
    p.add_argument('--dry-run', action='store_true',
                   help='Print what would be loaded and written, then exit. Opens no '
                        'ROOT file and creates nothing.')
    p.add_argument('--low-memory', action='store_true',
                   help='Load only the branches the requested figures need, and no '
                        'systematics trees. Refuses figures that draw a systematic band.')
    if with_sys_set:
        p.add_argument('--systematics-set', default=None,
                       help='Name of a set in --sets-file; overrides the `systematics` '
                            'list of every SpineSystematics artist, so the one TOML can '
                            'produce the xsec / flux / detector / ... breakdowns.')
        p.add_argument('--sets-file', default=str(Path(__file__).resolve().parent / 'systematic_sets.toml'),
                       help='TOML file with a [sets] table of named systematic lists.')
    return p


def stem_for(name):
    """Output file stem for a figure/variable name (matches make*Plots.py)."""
    return f'plot_{name}'


def apply_systematics_set(cfg, names):
    """
    Set the `systematics` list of every SpineSystematics artist in a loaded
    analysis-TOML dict to `names`. Returns the number of artists changed. Pure:
    mutates and returns a count, no I/O, so it is unit-testable without ROOT.
    """
    count = 0
    for fig in cfg.get('figure', []):
        for art in fig.get('artists', []):
            if art.get('type') == 'SpineSystematics':
                art['systematics'] = list(names)
                count += 1
    return count


def load_set(sets_file, name):
    """Return the list of systematic names for `name` from a [sets] TOML file."""
    import toml
    sets = toml.load(sets_file).get('sets', {})
    if name not in sets:
        raise SystemExit(f"[ERROR] systematics set {name!r} not in {sets_file}; "
                         f"available: {sorted(sets)}")
    return sets[name]


# Artist keys that name a [variables] entry, for the types --low-memory supports.
_VARIABLE_KEYS = ('variable', 'xvariable', 'yvariable')
_LOW_MEMORY_TYPES = {'SpineSpectra1D', 'SpineSpectra2D', 'SpineSpectraCutFlow',
                     'SpineSpectraNMinus1', 'LeadingParticleConfusion'}


def _names(expression):
    """Identifiers in a cut/mask/precompute expression (a superset of its branches)."""
    return set(re.findall(r'[A-Za-z_]\w*', str(expression)))


def low_memory_config(cfg, figures):
    """
    Reduce a loaded analysis-TOML dict to what `figures` need: those figures,
    their variables, no systematics, and per sample only the needed
    `precompute` entries and `branches`. `branches` may still hold names that
    are not in the file (see keep_available_branches). Mutates and returns
    cfg. Raises SystemExit for figures it cannot make unchanged. No I/O.
    """
    defined = {f['name']: f for f in cfg.get('figure', [])}
    variables, needed, problems = set(), {cfg['analysis']['category_branch']}, []
    for name in figures:
        if name not in defined:
            problems.append(f'{name}: not a [[figure]] in the TOML')
            continue
        for art in defined[name].get('artists', []):
            error = art.get('draw_kwargs', {}).get('draw_error')
            if art['type'] not in _LOW_MEMORY_TYPES:
                problems.append(f"{name}: artist type {art['type']} is not supported")
            elif error:
                problems.append(f"{name}: draws the '{error}' error band, which needs the systematics trees")
            variables |= {art[key] for key in _VARIABLE_KEYS if key in art}
            for cut in art.get('cuts', {}):
                needed |= _names(cut)
            if art['type'] == 'LeadingParticleConfusion':
                needed |= {f'true_pdg_from_reco_{p}' for p in ('photon', 'ele', 'muon', 'pion', 'proton')}
    problems += [f'variable {v} is not defined in the TOML'
                 for v in sorted(variables - set(cfg.get('variables', {})))]
    if problems:
        raise SystemExit('[ERROR] --low-memory cannot make:\n  ' + '\n  '.join(problems))

    cfg['figure'] = [f for f in cfg['figure'] if f['name'] in figures]
    cfg['variables'] = {k: v for k, v in cfg['variables'].items() if k in variables}
    cfg['analysis'].pop('binned_covariance_systematic', None)
    for var in cfg['variables'].values():
        needed |= {var['key']} | _names(var.get('mask') or '')

    for sample in cfg['samples'].values():
        want = needed | _names(sample.get('presel') or '')
        if sample.get('weight_branch'):
            want.add(sample['weight_branch'])
        # Backwards, because an expression may use entries defined before it.
        precompute = []
        for key, expression in reversed(list((sample.get('precompute') or {}).items())):
            if key in want:
                precompute.append((key, expression))
                want |= _names(expression)
        sample['precompute'] = dict(reversed(precompute))
        sample['branches'] = sorted(want)
        sample['systematics'] = []
        sample['print_sys'] = False
    return cfg


def keep_available_branches(cfg, input_path):
    """Drop names that are not branches of the sample's trees (precomputed
    columns, function names). Reads only the tree headers."""
    import uproot
    with uproot.open(input_path) as rf:
        for sample in cfg['samples'].values():
            for tree in sample['trees']:
                present = set(rf[f"events/{sample['key']}/{tree}"].keys())
                sample['branches'] = [b for b in sample['branches'] if b in present]


def dry_run(args):
    """Report the plan without opening the input file (no data is loaded)."""
    import toml
    cfg = toml.load(args.toml)
    if getattr(args, 'low_memory', False):
        low_memory_config(cfg, args.figures)
        print('[DRY RUN] Low memory: no systematics trees; the branch counts below may '
              'include a few names that are not in the file')
    inp = Path(args.input)
    size = f'{inp.stat().st_size / 1e9:.1f} GB' if inp.exists() else 'MISSING'
    out = Path(args.output_dir)
    known = set(cfg.get('variables', {})) | {f.get('name') for f in cfg.get('figure', [])}
    print(f'[DRY RUN] TOML:       {args.toml}')
    print(f'[DRY RUN] Input:      {inp} ({size}) -- would be read with ROOT')
    for name, smp in cfg.get('samples', {}).items():
        print(f"[DRY RUN] Sample {name}: key={smp.get('key')} trees={smp.get('trees')} "
              f"{len(smp.get('branches', []))} branches")
    print(f'[DRY RUN] Output dir: {out} ({"exists" if out.exists() else "would be created"})')
    if getattr(args, 'systematics_set', None):
        knobs = load_set(args.sets_file, args.systematics_set)
        n_artists = apply_systematics_set(cfg, knobs)
        print(f'[DRY RUN] Systematics set: {args.systematics_set} ({len(knobs)} names) '
              f'-> applied to {n_artists} SpineSystematics artist(s)')
    for name in args.figures:
        miss = '' if name in known else ' (NOT in TOML variables/figures - would be skipped)'
        over = ' (would OVERWRITE)' if (out / 'png' / f'{stem_for(name)}.png').exists() else ''
        print(f'[DRY RUN] Figure {name} -> png/{stem_for(name)}.png / pkl/{stem_for(name)}.pkl{miss}{over}')
    print('[DRY RUN] Memory: each sample loads its tree(s) with the listed branches into '
          'pandas (all rows). Check free memory before a real run.')


_LATEX_SPECIAL = {'\\': r'\textbackslash{}', '&': r'\&', '%': r'\%', '$': r'\$', '#': r'\#',
                  '_': r'\_', '{': r'\{', '}': r'\}', '~': r'\textasciitilde{}', '^': r'\^{}'}


def latex_escape(text):
    """Escape LaTeX special characters, leaving $...$ math segments untouched
    (e.g. 'G4 $\\pi^{+}$ reinteraction' keeps its math)."""
    parts = str(text).split('$')
    if len(parts) % 2 == 0:  # unbalanced $: treat everything as text
        parts = [str(text)]
    out = []
    for i, part in enumerate(parts):
        if i % 2 == 1:
            out.append(f'${part}$')
        else:
            out.append(''.join(_LATEX_SPECIAL.get(c, c) for c in part))
    return ''.join(out)


def latex_table(rows, total, key, header, caption, label, top=10):
    """One two-column table (systematic, value in %), in the owner's format."""
    ranked = sorted(rows, key=lambda r: -r[key] if math.isfinite(r[key]) else 0.0)[:top]
    t = [r'\begin{table}[]', r'    \centering', r'    \begin{tabular}{l|c}', r'    \hline',
         f'    Systematic & {header} (\\%) \\\\', r'    \hline']
    for r in ranked:
        t.append(f'    {latex_escape(r["label"])} & {100 * r[key]:.2f} \\\\')
    if total is not None:
        t += [r'    \hline', f'    Total & {100 * total[key]:.2f} \\\\']
    t += [r'    \hline', r'    \end{tabular}', f'    \\caption{{{caption}}}', f'    \\label{{{label}}}',
          r'\end{table}']
    return '\n'.join(t)


def write_systematics_tables(ana, name, stem, out, set_name=None, top=10):
    """
    For every SpineSystematics artist in figure `name` (anything with a
    `ranking()` method), print the top `top` systematics and write
      <out>/tables/<stem>_top<top>.txt   the printed tables
      <out>/tables/<stem>_top<top>.tex   the same two rankings as LaTeX tables
      <out>/tables/<stem>_ranking.csv     every systematic, sorted
    Two rankings: integrated fractional uncertainty (on the total event count,
    correlations included) and the RMS over bins of the per-bin uncertainty.
    """
    fig = getattr(ana, '_figures', {}).get(name)
    artists = [a for a in getattr(fig, '_artists', []) if hasattr(a, 'ranking')]
    if not artists:
        return
    tdir = out / 'tables'
    tdir.mkdir(exist_ok=True)
    lines, csv_rows, tex = [], ['artist,rank,name,label,integrated,max_bin,rms_bins'], []
    set_label = set_name or 'toml systematics'
    for k, art in enumerate(artists):
        rows, total = art.ranking()
        if not rows:
            continue
        title = getattr(art, '_title', None) or name
        head = f'{name} [{set_label}]' + (f' artist {k}: {title}' if len(artists) > 1 else '')
        tag = '-'.join(x for x in (name, set_name, str(k) if len(artists) > 1 else None) if x)
        tag = ''.join(c if c.isalnum() or c in '-:' else '-' for c in tag)
        for key, header, what in (('integrated', 'Integrated Uncertainty', 'integrated uncertainty on the total event count'),
                                  ('rms_bins', 'RMS Uncertainty', 'RMS over bins of the per-bin uncertainty')):
            caption = (f'Top {min(top, len(rows))} of {len(rows)} systematics ({latex_escape(set_label)}) '
                       f'for {latex_escape(name)}, ranked by {what}.')
            tex.append(latex_table(rows, total, key, header, caption, f'tab:{tag}-{key.replace("_", "-")}', top))
        # Two rankings, two columns each: integrated (total event count, correlations
        # included) and RMS over bins (per-bin size, so shape-only systematics show up).
        for key, what in (('integrated', 'integrated uncertainty (total event count)'),
                          ('rms_bins', 'RMS over bins of the per-bin uncertainty')):
            ranked = sorted(rows, key=lambda r: -r[key] if math.isfinite(r[key]) else 0.0)
            lines.append(f'Top {min(top, len(ranked))} of {len(rows)} systematics by {what} -- {head}')
            lines.append(f'{"systematic":<40}{key.replace("_bins", " bins"):>12}')
            for r in ranked[:top]:
                lines.append(f'{str(r["label"])[:40]:<40}{r[key]:>11.2%}')
            if total is not None:
                lines.append(f'{"Total (all " + str(len(rows)) + ")":<40}{total[key]:>11.2%}')
            lines.append('')
        for i, r in enumerate(rows, 1):
            label = str(r['label']).replace('"', "'")
            csv_rows.append(f'{k},{i},{r["name"]},"{label}",{r["integrated"]:.6g},{r["max_bin"]:.6g},{r["rms_bins"]:.6g}')
    if not lines:
        return
    text = '\n'.join(lines)
    print(text, flush=True)
    (tdir / f'{stem}_top{top}.txt').write_text(text + '\n')
    (tdir / f'{stem}_top{top}.tex').write_text('\n\n'.join(tex) + '\n')
    (tdir / f'{stem}_ranking.csv').write_text('\n'.join(csv_rows) + '\n')


def run_figures(args):
    """Real run. Heavy imports are here so --dry-run / tests need no ROOT."""
    import pickle
    import tempfile
    os.environ.setdefault('MPLBACKEND', 'Agg')
    os.environ.setdefault('MEDULLA_PLOT_DIR', SPINEPLOT + '/')
    if SPINEPLOT not in sys.path:
        sys.path.append(SPINEPLOT)
    import matplotlib.pyplot as plt
    from efficiency import SpineEfficiency  # noqa: F401  (registers the artist type)
    from analysis import Analysis
    from utilities import relayout_figure

    low_memory = getattr(args, 'low_memory', False)
    if low_memory:  # refuse unsupported figures before creating anything
        import toml
        low_memory_config(toml.load(args.toml), args.figures)

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / 'png').mkdir(exist_ok=True)
    (out / 'pkl').mkdir(exist_ok=True)

    # For a systematics set or --low-memory, write a temp TOML with the changed
    # config and hand that to Analysis. The original is untouched.
    toml_for_analysis = args.toml
    tmp_toml = None
    if getattr(args, 'systematics_set', None) or low_memory:
        import toml as _toml
        cfg = _toml.load(args.toml)
        if getattr(args, 'systematics_set', None):
            knobs = load_set(args.sets_file, args.systematics_set)
            n = apply_systematics_set(cfg, knobs)
            print(f'[INFO] -- systematics set {args.systematics_set}: {len(knobs)} names '
                  f'applied to {n} artist(s)', flush=True)
        if low_memory:
            low_memory_config(cfg, args.figures)
            keep_available_branches(cfg, args.input)
            print('[INFO] -- low memory: no systematics trees; branches per sample: '
                  + ', '.join(f"{k} {len(v['branches'])}" for k, v in cfg['samples'].items()), flush=True)
        fd = tempfile.NamedTemporaryFile('w', suffix='.toml', delete=False, dir=out)
        _toml.dump(cfg, fd)
        fd.close()
        tmp_toml = fd.name
        toml_for_analysis = tmp_toml

    ana = Analysis(toml_for_analysis, args.input)
    failed = []
    for name in args.figures:
        stem = stem_for(name)
        print(f'[INFO] -- Making {name} -> {out / stem}.png', flush=True)
        try:
            fig = ana.run_interactively(name)
            fig.set_size_inches(10, 8)
            # Legend size and headroom depend on the figure size.
            relayout_figure(fig)
            for ax in fig.axes:
                leg = ax.get_legend()
                if leg is not None:
                    leg.get_frame().set_facecolor('white')
                    leg.get_frame().set_alpha(0.8)  # hides cut lines behind it; data is kept below by the headroom
            plt.savefig(out / 'png' / f'{stem}.png', dpi=300, bbox_inches='tight')
            with open(out / 'pkl' / f'{stem}.pkl', 'wb') as f:
                pickle.dump(fig, f)
            # Top-10 systematics table(s) for SpineSystematics figures (no-op otherwise).
            try:
                write_systematics_tables(ana, name, stem, out, getattr(args, 'systematics_set', None))
            except Exception as e:  # a table problem must not lose the figure
                print(f'[WARN] -- ranking table for {name} failed: {type(e).__name__}: {e}', flush=True)
        except Exception as e:  # keep going so one bad figure does not lose the rest
            print(f'[ERROR] -- {name} failed: {type(e).__name__}: {e}', flush=True)
            failed.append(name)
        finally:
            plt.close('all')
    if tmp_toml is not None:
        try:
            os.unlink(tmp_toml)
        except OSError:
            pass
    print(f'[INFO] -- Done. {len(args.figures) - len(failed)}/{len(args.figures)} '
          f'figures written to {out}')
    if low_memory:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6  # kB on Linux
        print(f'[INFO] -- Peak memory: {peak:.2f} GB')
    return failed


def main(description, default_figures, with_sys_set=False):
    args = build_parser(description, default_figures, with_sys_set=with_sys_set).parse_args()
    if args.dry_run:
        dry_run(args)
        return
    failed = run_figures(args)
    if failed:
        print(f'[ERROR] -- Failed: {failed}')
        sys.exit(1)
