import os
from pathlib import Path
import re
from typing import Dict, Optional, Set, Tuple

from matplotlib import pyplot as plt
import toml
import uproot

from confusion import ConfusionMatrix
from efficiency import SpineEfficiency
from figure import SimpleFigure, SpineFigure
from roc import ROCCurve
from sample import Sample
from spectra1d import SpineSpectra1D
from spectra2d import SpineSpectra2D
from style import Style
from systematic import load_systematics_cache, save_systematics_cache
from ternary import Ternary
from variable import Variable


SPINEPLOT_DIR = Path(__file__).resolve().parent


class ConfigException(Exception):
    pass


class Analysis:
    """
    The Analysis class is used to containerize the plotting of the
    ensemble of samples for a variety of variables and plotting styles.
    """

    def __init__(
        self,
        toml_path,
        rf_path,
        workers: int = 1,
        chunk_size: Optional[int] = None,
        shard: Optional[Tuple[int, int]] = None,
        save_systematics: Optional[str] = None,
        load_systematics: Optional[str] = None,
        output_dir: Optional[str] = None,
        all_variables: bool = False,
        all_systematics: bool = False,
        systematics_only: bool = False,
    ) -> None:
        self._toml_path = toml_path
        self._rf_path = str(rf_path)
        self._config = toml.load(self._toml_path)
        for table in self._config.get('this_includes', []):
            Analysis.handle_include(self._config, table)
        rf = uproot.open(rf_path)

        # Load the output path
        if output_dir is not None:
            self._output_path = str(output_dir)
        elif 'output' in self._config:
            self._output_path = self._config['output']['path']
        else:
            raise ConfigException(
                f"No output path defined in the TOML file. Please check for a valid output configuration block in the TOML file ('{toml_path}')."
            )

        # Load the categories table
        self._categories = dict()
        for ci, cat in enumerate(self._config['analysis']['category_assignment']):
            self._categories.update({c: self._config['analysis']['category_labels'][ci] for c in cat})
        self._colors = {
            c: self._config['analysis']['category_colors'][ci]
            for ci, c in enumerate(self._config['analysis']['category_labels'])
        }
        self._category_types = {
            c: self._config['analysis']['category_types'][ci]
            for ci, c in enumerate(self._config['analysis']['category_labels'])
        }

        # Initialize the samples
        if 'samples' not in self._config:
            raise ConfigException(
                f"No samples defined in the TOML file. Please check for a valid sample configuration block in the TOML file ('{toml_path}')."
            )
        self._samples = {
            name: Sample(
                name,
                rf,
                self._config['analysis']['category_branch'],
                rf_path=rf_path,
                **self._config['samples'][name],
            )
            for name in self._config['samples']
        }

        # Load the plot styles table
        if 'style' not in self._config:
            raise ConfigException(
                f"No plot styles defined in the TOML file. Please check for a valid plot style configuration block (table='styles') in the TOML file ('{toml_path}')."
            )
        self._styles = {x['name']: Style(**x) for x in self._config['style']}

        # Load the variable table
        if 'variables' not in self._config:
            raise ConfigException(
                f"No variables defined in the TOML file. Please check for a valid variable configuration block (table='variables') in the TOML file ('{toml_path}')."
            )
        self._variables = {
            name: Variable(name, **self._config['variables'][name])
            for name in self._config['variables']
        }

        # Inspect configured figures to determine which variables and error
        # recipes are actually needed.
        figures_cfg = self._config.get('figure', [])
        needed_vars, requested_errors = self._collect_figure_requirements(figures_cfg)

        recipes = self._config.get('systematic_recipe', list())

        # Register variables with samples (skipping systematics registration for
        # variables that are not plotted unless --all-variables is set).
        sys_var_names = set(self._variables.keys()) if all_variables else needed_vars
        for s in self._samples.values():
            for vname, v in self._variables.items():
                s.register_variable(
                    v,
                    self._categories,
                    register_systematics=(vname in sys_var_names),
                )

        # Load cached systematics if requested.
        cache_meta = None
        cache_covs = None
        if load_systematics is not None:
            cache_meta, cache_covs = load_systematics_cache(load_systematics)

        # Process systematics per sample.
        for sname, s in self._samples.items():
            if cache_meta is not None:
                smeta = cache_meta.get('samples', {}).get(sname, {})
                s.process_systematics(
                    recipes,
                    cached_data=(smeta, cache_covs),
                    skip_recipes=(shard is not None),
                )
            else:
                if all_systematics:
                    req_systs = None
                else:
                    req_systs = self._resolve_required_raw_systematics(
                        s, recipes, requested_errors
                    )
                s.process_systematics(
                    recipes,
                    required_systematics=req_systs,
                    workers=workers,
                    chunk_size=chunk_size,
                    shard=shard,
                    skip_recipes=(shard is not None),
                )

        # Save raw-exposure systematics cache before any exposure rescaling.
        if save_systematics is not None:
            sys_vars = {
                v._key: v for vname, v in self._variables.items() if vname in sys_var_names
            }
            save_systematics_cache(
                save_systematics,
                self._samples,
                variables=sys_vars,
                shard=shard,
                raw_only=(shard is not None),
            )

        self._figures = dict()
        self._artists = list()
        if systematics_only or shard is not None:
            return

        # Load the artists table
        if 'figure' not in self._config:
            raise ConfigException(
                f"No figures defined in the TOML file. Please check for a valid figure configuration block (table='figure') in the TOML file ('{toml_path}')."
            )
        for fig in self._config['figure']:
            if fig['type'] == 'SimpleFigure':
                with self._styles[fig['style']] as style:
                    self._figures[fig['name']] = SimpleFigure(
                        fig.get('figsize', style.default_figsize),
                        style,
                        fig.get('title', style.default_title),
                    )
                    for x in fig['artists']:
                        restrict_categories = {}
                        group_setting = x.get('groups', [])
                        if group_setting:
                            for g in group_setting:
                                restrict_categories.update(
                                    {k: v for k, v in self._categories.items() if v == g}
                                )
                        else:
                            restrict_categories = self._categories.copy()

                        if x['type'] == 'SpineSpectra1D':
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [
                                    k
                                    for k, v in self._variables[x['variable']]._validity_check.items()
                                    if not v
                                ]
                                raise ConfigException(
                                    f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)})."
                                )

                            art = SpineSpectra1D(
                                self._variables[x['variable']],
                                restrict_categories,
                                self._colors,
                                self._category_types,
                                x.get('title', None),
                                x.get('xrange', None),
                                x.get('xtitle', None),
                                x.get('yrange', None),
                                x.get('ytitle', None),
                            )
                            draw_kwargs = dict(x.get('draw_kwargs', {}))
                            draw_kwargs['draw_error'] = draw_kwargs.get('draw_error', None)
                            if 'legend_kwargs' in x and 'legend_kwargs' not in draw_kwargs:
                                draw_kwargs['legend_kwargs'] = x['legend_kwargs']
                            self._figures[fig['name']].register_spine_artist(
                                art, draw_kwargs=draw_kwargs
                            )
                            self._artists.append(art)
                        elif x['type'] == 'SpineSpectra2D':
                            if (
                                not all(self._variables[x['xvariable']]._validity_check.values())
                                or not all(self._variables[x['yvariable']]._validity_check.values())
                            ):
                                missing_samples = [
                                    k
                                    for k, v in self._variables[x['xvariable']]._validity_check.items()
                                    if not v
                                ] + [
                                    k
                                    for k, v in self._variables[x['yvariable']]._validity_check.items()
                                    if not v
                                ]
                                raise ConfigException(
                                    f"Variable '{x['xvariable']}' or '{x['yvariable']}' not found in all samples ({' '.join(missing_samples)})."
                                )

                            art = SpineSpectra2D(
                                [self._variables[x['xvariable']], self._variables[x['yvariable']]],
                                restrict_categories,
                                self._colors,
                                self._category_types,
                                x.get('title', None),
                                x.get('xrange', None),
                                x.get('xtitle', None),
                                x.get('yrange', None),
                                x.get('ytitle', None),
                            )
                            self._figures[fig['name']].register_spine_artist(
                                art, draw_kwargs=x.get('draw_kwargs', {})
                            )
                            self._artists.append(art)
                        elif x['type'] == 'SpineEfficiency':
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [
                                    k
                                    for k, v in self._variables[x['variable']]._validity_check.items()
                                    if not v
                                ]
                                raise ConfigException(
                                    f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)})."
                                )

                            show_option = x.get('draw_kwargs', {}).get('show_option', 'table')
                            npts = x.get('draw_kwargs', {}).get('npts', 1e6)

                            art = SpineEfficiency(
                                self._variables[x['variable']],
                                restrict_categories,
                                x['cuts'],
                                x.get('title', None),
                                x.get('xrange', None),
                                x.get('xtitle', None),
                                show_option,
                                npts,
                            )
                            self._figures[fig['name']].register_spine_artist(
                                art, draw_kwargs=x.get('draw_kwargs', {})
                            )
                            self._artists.append(art)
                        elif x['type'] == 'ConfusionMatrix':
                            if not all(
                                [
                                    all(self._variables[x['true_labels']]._validity_check.values()),
                                    all(
                                        self._variables[x['predicted_labels']]._validity_check.values()
                                    ),
                                ]
                            ):
                                missing_samples = [
                                    k
                                    for k, v in self._variables[
                                        x['true_labels']
                                    ]._validity_check.items()
                                    if not v
                                ] + [
                                    k
                                    for k, v in self._variables[
                                        x['predicted_labels']
                                    ]._validity_check.items()
                                    if not v
                                ]
                                raise ConfigException(
                                    f"Variable '{x['true_labels']}' or '{x['predicted_labels']}' not found in all samples ({' '.join(missing_samples)})."
                                )

                            kwargs = {
                                k: v
                                for k, v in x.items()
                                if k
                                not in [
                                    'type',
                                    'true_labels',
                                    'predicted_labels',
                                    'groups',
                                    'draw_kwargs',
                                ]
                            }
                            art = ConfusionMatrix(
                                restrict_categories,
                                self._variables[x['true_labels']],
                                self._variables[x['predicted_labels']],
                                **kwargs,
                            )
                            self._figures[fig['name']].register_spine_artist(
                                art, draw_kwargs=x.get('draw_kwargs', {})
                            )
                            self._artists.append(art)
                        elif x['type'] == 'ROCCurve':
                            if not all(
                                all(self._variables[disc]._validity_check.values())
                                for disc in x['discriminant_scores']
                            ):
                                missing_samples = [
                                    k
                                    for disc in x['discriminant_scores']
                                    for k, v in self._variables[disc]._validity_check.items()
                                    if not v
                                ]
                                raise ConfigException(
                                    f"Variable in {x['discriminant_scores']} not found in all samples ({' '.join(missing_samples)})."
                                )

                            disc = {
                                g: self._variables[x['discriminant_scores'][i]]
                                for i, g in enumerate(x['groups'])
                            }
                            art = ROCCurve(
                                restrict_categories,
                                x['labels'],
                                x['pos_label'],
                                disc,
                                x.get('background', None),
                                x.get('title', None),
                            )
                            self._figures[fig['name']].register_spine_artist(
                                art, draw_kwargs=x.get('draw_kwargs', {})
                            )
                            self._artists.append(art)
                        elif x['type'] == 'Ternary':
                            if not all(
                                all(self._variables[x[v]]._validity_check.values())
                                for v in ['var0', 'var1', 'var2']
                            ):
                                missing_samples = [
                                    k
                                    for v in ['var0', 'var1', 'var2']
                                    for k, val in self._variables[x[v]]._validity_check.items()
                                    if not val
                                ]
                                raise ConfigException(
                                    f"Ternary variable not found in all samples ({' '.join(missing_samples)})."
                                )

                            art = Ternary(
                                self._variables[x['var0']],
                                self._variables[x['var1']],
                                self._variables[x['var2']],
                                restrict_categories,
                                x.get('title', None),
                            )
                            self._figures[fig['name']].register_spine_artist(
                                art, draw_kwargs=x.get('draw_kwargs', {})
                            )
                            self._artists.append(art)

    @staticmethod
    def _collect_figure_requirements(figures_cfg) -> Tuple[Set[str], Set[str]]:
        """Collect variable names and draw_error recipe names used by configured figures."""
        used_vars: Set[str] = set()
        requested_errors: Set[str] = set()
        for fig in figures_cfg:
            for art in fig.get('artists', []):
                for field in ('variable', 'xvariable', 'yvariable', 'true_labels', 'predicted_labels', 'var0', 'var1', 'var2'):
                    if field in art:
                        used_vars.add(art[field])
                for disc in art.get('discriminant_scores', []):
                    used_vars.add(disc)
                draw_err = art.get('draw_kwargs', {}).get('draw_error')
                if draw_err:
                    requested_errors.add(draw_err)
        return used_vars, requested_errors

    @staticmethod
    def _resolve_required_raw_systematics(
        sample: Sample,
        recipes,
        requested_errors: Set[str],
    ) -> Set[str]:
        """
        Walk the systematic recipe DAG backwards from `requested_errors` to
        determine the minimal set of raw systematic branch names needed on
        `sample`.
        """
        if not requested_errors:
            return set()

        raw_keys = set(sample._systematics.keys())
        available = set(raw_keys)
        deps: Dict[str, list] = {}

        exclude = ['_nsigma', '_sigma']
        exclude_pat = '|'.join(re.escape(x) for x in exclude)
        for recipe in recipes:
            regxp = re.compile(rf'^(?!.*(?:{exclude_pat})).*{recipe["pattern"]}.*$')
            matched = [k for k in available if regxp.match(k)]
            if matched:
                deps[recipe['name']] = matched
                available.add(recipe['name'])

        required_raw: Set[str] = set()
        visited: Set[str] = set()
        stack = list(requested_errors)
        while stack:
            name = stack.pop()
            if name in visited:
                continue
            visited.add(name)
            if name in raw_keys:
                required_raw.add(name)
            if name in deps:
                stack.extend(deps[name])

        return required_raw

    def override_exposure(self, sample_name, exposure, exposure_type='pot') -> None:
        if sample_name not in self._samples:
            raise ConfigException(
                f"Sample '{sample_name}' not found in sample list when attempting to override exposure. Please check the sample configuration block in the TOML file ('{self._toml_path}')."
            )
        self._samples[sample_name].override_exposure(exposure, exposure_type)

    def run(self, close_figs=True) -> None:
        if self._config['analysis']['ordinate_sample'] not in self._samples:
            raise ConfigException(
                f"Ordinate sample '{self._config['analysis']['ordinate_sample']}' not found in sample list. Please check the sample configuration block (table='samples') in the TOML file ('{self._toml_path}')."
            )
        ordinate = self._samples[self._config['analysis']['ordinate_sample']]
        for s in self._samples.values():
            s.set_weight(target=ordinate)

        for artist in self._artists:
            for sample in self._samples.values():
                artist.add_sample(sample, sample == ordinate)

        if not os.path.exists(self._output_path):
            os.makedirs(self._output_path)
        for figname, figure in self._figures.items():
            figure.create()
            figure.figure.savefig(f"{self._output_path}/{figname}.png")
            if close_figs:
                figure.close()

    def run_interactively(self, figure) -> SpineFigure:
        if self._config['analysis']['ordinate_sample'] not in self._samples:
            raise ConfigException(
                f"Ordinate sample '{self._config['analysis']['ordinate_sample']}' not found in sample list. Please check the sample configuration block (table='samples') in the TOML file ('{self._toml_path}')."
            )
        ordinate = self._samples[self._config['analysis']['ordinate_sample']]
        for s in self._samples.values():
            s.set_weight(target=ordinate)

        for artist in self._artists:
            for sample in self._samples.values():
                artist.add_sample(sample, sample == ordinate)

        self._figures[figure].create()
        return self._figures[figure].figure

    @staticmethod
    def handle_include(config, table):
        inc_path = Path(table['file'])
        if not inc_path.is_absolute() and not inc_path.exists():
            alt = SPINEPLOT_DIR / inc_path
            if alt.exists():
                inc_path = alt
        with open(inc_path, 'r') as f:
            c = toml.load(f)
            if 'choose' in table:
                for key, value in table['choose'].items():
                    if key in config:
                        config[key].update({k: c[key][k] for k in value})
                    else:
                        config[key] = {v: c[key][v] for v in value}
            else:
                for key, value in c.items():
                    if key in config:
                        config[key].update(value)
                    else:
                        config[key] = value
