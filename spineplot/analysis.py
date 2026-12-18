import os
import toml
import uproot
from matplotlib import pyplot as plt

from sample import Sample
from systematic import Systematic, BinnedCovarianceSystematic, read_gundam_binning, g4_fractional_covariance
from figure import SpineFigure, SimpleFigure
from spectra1d import SpineSpectra1D, SpineSpectraCutFlow, SpineSystematics, SpineSpectraNMinus1
from spectra2d import SpineSpectra2D
from efficiency import SpineEfficiency
from confusion import ConfusionMatrix
from particle_confusion import LeadingParticleConfusion
from roc import ROCCurve
from ternary import Ternary
from style import Style
from variable import Variable

class ConfigException(Exception):
    pass

class Analysis:
    """
    The Analysis class is used to containerize the plotting of the
    ensemble of samples for a variety of variables and plotting styles.

    Attributes
    ----------
    _toml_path : str
        The path to the TOML configuration file for the analysis.
    _config : dict
        The configuration dictionary loaded from the TOML file.
    _output_path : str
        The path to the output directory for the analysis.
    _ordinate_sample : str
        The name of the sample to use as the ordinate for the analysis.
    _category_tree : str
        The label of the branch corresponding to the category label in
        the input TTree.
    """
    def __init__(self, toml_path, rf_path) -> None:
        """
        Initializes the Analysis object with the given kwargs.

        Parameters
        ----------
        toml_path : str
            The path to the TOML configuration file for the analysis.
        rf_path : str
            The path to the ROOT file containing the data.

        Returns
        -------
        None
        """
        self._toml_path = toml_path
        self._config = toml.load(self._toml_path)
        for table in self._config.get('this_includes', []):
            Analysis.handle_include(self._config, table)
        rf = uproot.open(rf_path)

        # Load the output path
        if 'output' not in self._config.keys():
            raise ConfigException(f"No output path defined in the TOML file. Please check for a valid output configuration block in the TOML file ('{toml_path}').")
        self._output_path = self._config['output']['path']

        # Load the categories table
        self._categories = dict()
        for ci, cat in enumerate(self._config['analysis']['category_assignment']):
            print(f"Assigning category label '{self._config['analysis']['category_labels'][ci]}' to category values {cat}.")
            self._categories.update({c : self._config['analysis']['category_labels'][ci] for c in cat})
        self._colors = {c : self._config['analysis']['category_colors'][ci] for ci, c in enumerate(self._config['analysis']['category_labels'])}
        self._category_types = {c : self._config['analysis']['category_types'][ci] for ci, c in enumerate(self._config['analysis']['category_labels'])}

        # Initialize the samples
        if 'samples' not in self._config.keys():
            raise ConfigException(f"No samples defined in the TOML file. Please check for a valid sample configuration block in the TOML file ('{toml_path}').")
        self._samples = {name: Sample(name, rf, self._config['analysis']['category_branch'], **self._config['samples'][name]) for name in self._config['samples']}

        # Load the plot styles table
        if 'style' not in self._config.keys():
            raise ConfigException(f"No plot styles defined in the TOML file. Please check for a valid plot style configuration block (table='styles') in the TOML file ('{toml_path}').")
        self._styles = {x['name'] : Style(**x) for x in self._config['style']}

        # Load the variable table
        if 'variables' not in self._config.keys():
            raise ConfigException(f"No variables defined in the TOML file. Please check for a valid variable configuration block (table='variables') in the TOML file ('{toml_path}').")
        self._variables = {name: Variable(name, **self._config['variables'][name]) for name in self._config['variables']}

        # Register variables with samples
        if 'systematic_recipe' in self._config.keys():
            recipes = self._config['systematic_recipe']
        else:
            recipes = list()
        for s in self._samples.values():
            for v in self._variables.values():
                s.register_variable(v, self._categories)
            s.process_systematics(recipes)

        # Systematics defined by a fractional covariance in bins of one
        # variable (e.g. GEANT4 reinteractions, built GUNDAM-style from a
        # separate sample's multisim universes). Added after the recipes so
        # they appear as ordinary systematics of their target sample.
        self._add_binned_covariance_systematics()

        # Load the artists table
        if 'figure' not in self._config.keys():
            raise ConfigException(f"No figures defined in the TOML file. Please check for a valid figure configuration block (table='figure') in the TOML file ('{toml_path}').")
        self._figures = dict()
        self._artists = list()
        for fig in self._config['figure']:
            if fig['type'] == 'SimpleFigure':
                with self._styles[fig['style']] as style:
                    self._figures[fig['name']] = SimpleFigure(fig.get('figsize', style.default_figsize), style, fig.get('title', style.default_title))
                    for x in fig['artists']:

                        # Check if the artist is restricted to certain
                        # groups. This allows for some additional
                        # amount of control over the plotting. See
                        # `_resolve_category_groups` for the accepted
                        # forms of a `groups` entry (label string or
                        # integer index) and its failure behavior.
                        restrict_categories = self._resolve_category_groups(
                            x.get('groups', []), x.get('type'), fig['name'], key='groups'
                        )
                    
                        if x['type'] == 'SpineSpectra1D':
                            # Check if the variable is present in all samples
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [k for k, v in self._variables[x['variable']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)}).")
                            
                            # Create the artist
                            art = SpineSpectra1D(self._variables[x['variable']], restrict_categories,
                                                 self._colors, self._category_types, x.get('title', None),
                                                 x.get('xrange', None), x.get('xtitle', None),
                                                 x.get('yrange', None), x.get('ytitle', None))
                            draw_kwargs = x.get('draw_kwargs', {})
                            draw_kwargs['draw_error'] = draw_kwargs.get('draw_error', None)
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=draw_kwargs)
                            self._artists.append(art)
                        elif x['type'] == 'SpineSpectraCutFlow':
                            # Check if the variable is present in all samples
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [k for k, v in self._variables[x['variable']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)}).")
                            art = SpineSpectraCutFlow(
                                self._variables[x['variable']], restrict_categories,
                                self._colors, self._category_types,
                                x['cuts'],
                                x.get('title', None), x.get('xrange', None), x.get('xtitle', None),
                                x.get('yrange', None), x.get('ytitle', None))
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)

                        elif x['type'] == 'SpineSpectraNMinus1':
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [k for k, v in self._variables[x['variable']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)}).")
                            art = SpineSpectraNMinus1(
                                self._variables[x['variable']], restrict_categories,
                                self._colors, self._category_types,
                                x['cuts'], x['excluded_cut'],
                                x.get('title', None), x.get('xrange', None), x.get('xtitle', None),
                                x.get('yrange', None), x.get('ytitle', None),
                                x.get('cut_lines', None))
                            draw_kwargs = x.get('draw_kwargs', {})
                            draw_kwargs['draw_error'] = draw_kwargs.get('draw_error', None)
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=draw_kwargs)
                            self._artists.append(art)

                        elif x['type'] == 'SpineSpectra2D':
                            # Check if the variables are present in all samples
                            if not all(self._variables[x['xvariable']]._validity_check.values()) or not all(self._variables[x['yvariable']]._validity_check.values()):
                                missing_samples = [k for k, v in self._variables[x['xvariable']]._validity_check.items() if not v] + [k for k, v in self._variables[x['yvariable']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['xvariable']}' or '{x['yvariable']}' not found in all samples ({' '.join(missing_samples)}).")
                            
                            # Create the artist
                            art = SpineSpectra2D([self._variables[x['xvariable']], self._variables[x['yvariable']]],
                                                  restrict_categories, self._colors, self._category_types,
                                                  x.get('title', None), x.get('xrange', None), x.get('xtitle', None),
                                                  x.get('yrange', None), x.get('ytitle', None))
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)
                        elif x['type'] == 'SpineEfficiency':
                            # Check if the variable is present in all samples
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [k for k, v in self._variables[x['variable']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)})")
                            
                            # Grab artist settings
                            draw_kwargs = dict(x.get('draw_kwargs', {}))
                            show_option = draw_kwargs.get('show_option', 'table')
                            npts = draw_kwargs.get('npts', 1e6)
                            show_counts = draw_kwargs.pop('show_counts', True)
                            
                            # Create the artist
                            art = SpineEfficiency(self._variables[x['variable']], restrict_categories,
                                                  x['cuts'], x.get('title', None), x.get('xrange', None),
                                                  x.get('xtitle', None), show_option, npts, show_counts)
                            # Pass category_colors from TOML so the efficiency plot uses
                            # the same colours as all other artists.
                            draw_kwargs['colors'] = {label: self._colors[label]
                                                     for label in self._colors
                                                     if label in restrict_categories.values()}
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=draw_kwargs)
                            self._artists.append(art)



                        elif x['type'] == 'ConfusionMatrix':
                            # Check if the true and predicted labels are present in all samples
                            if not all([self._variables[x['true_labels']]._validity_check.values(),
                                        self._variables[x['predicted_labels']]._validity_check.values()]):
                                missing_samples = [k for k, v in self._variables[x['true_labels']]._validity_check.items() if not v] + \
                                                  [k for k, v in self._variables[x['predicted_labels']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['true_labels']}' or '{x['predicted_labels']}' not found in all samples ({' '.join(missing_samples)}).")
                            
                            # Create the artist
                            kwargs = {k : v for k, v in x.items() if k not in ['type', 'true_labels', 'predicted_labels', 'groups', 'draw_kwargs']}
                            art = ConfusionMatrix(restrict_categories, self._variables[x['true_labels']],
                                                  self._variables[x['predicted_labels']], **kwargs)
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)

                        elif x['type'] == 'LeadingParticleConfusion':
                            art = LeadingParticleConfusion(restrict_categories, x.get('samples', None),
                                                           x.get('weighted', False), x.get('title', None))
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)

                        elif x['type'] == 'ROCCurve':
                            # Check if the discriminant scores are present in all samples
                            if not all([self._variables[disc]._validity_check.values() for disc in x['discriminant_scores']]):
                                missing_samples = [k for k, v in self._variables[disc]._validity_check.items() if not v for disc in x['discriminant_scores']]
                                raise ConfigException(f"Variable '{disc}' not found in all samples ({' '.join(missing_samples)}).")
                            
                            # Create the artist
                            disc = {g : self._variables[x['discriminant_scores'][i]] for i, g in enumerate(x['groups'])}
                            art = ROCCurve(restrict_categories, x['labels'], x['pos_label'], disc,
                                           x.get('background', None), x.get('title', None))
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)

                        elif x['type'] == 'Ternary':
                            # Check if the variables are present in all samples
                            if not all([self._variables[x[v]]._validity_check.values() for v in ['var0', 'var1', 'var2']]):
                                missing_samples = [k for k, v in self._variables[x[v]]._validity_check.items() for v in ['var0', 'var1', 'var2']]
                                raise ConfigException(f"Variable '{v}' not found in all samples ({' '.join(missing_samples)}).")

                            # Create the artist
                            art = Ternary(self._variables[x['var0']], self._variables[x['var1']], self._variables[x['var2']],
                                          restrict_categories, x.get('title', None))
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)

                        elif x['type'] == 'SpineSystematics':
                            # Check if the variable is present in all samples
                            if not all(self._variables[x['variable']]._validity_check.values()):
                                missing_samples = [k for k, v in self._variables[x['variable']]._validity_check.items() if not v]
                                raise ConfigException(f"Variable '{x['variable']}' not found in all samples ({' '.join(missing_samples)}).")

                            # All recipe names defined in the TOML (post-combination keys)
                            all_recipe_names = [r['name'] for r in self._config.get('systematic_recipe', [])]
                            # Subset requested in the artist block, or all recipes if unset
                            recipe_names = x.get('systematics', None)

                            # Optional: in fractional mode, normalize this
                            # artist's sigma by a *different* group's
                            # central-value histogram than its own (e.g. a
                            # background-restricted artist normalized by
                            # the signal yield, so its fractional band
                            # reads as "sigma as a fraction of the signal
                            # you're measuring" rather than "sigma as a
                            # fraction of the background itself"). Accepts
                            # the same label-string/integer-index forms as
                            # `groups`. Omit to keep the default behavior
                            # of normalizing by the artist's own `groups`.
                            normalize_setting = x.get('normalize_to', None)
                            if normalize_setting:
                                normalize_categories = self._resolve_category_groups(
                                    normalize_setting, x.get('type'), fig['name'], key='normalize_to'
                                )
                            else:
                                normalize_categories = None

                            art = SpineSystematics(
                                self._variables[x['variable']], restrict_categories,
                                self._colors, self._category_types,
                                recipe_names=recipe_names,
                                all_recipe_names=all_recipe_names,
                                title=x.get('title', None),
                                xrange=x.get('xrange', None),
                                xtitle=x.get('xtitle', None),
                                yrange=x.get('yrange', None),
                                ytitle=x.get('ytitle', None),
                                nuniv=x.get('nuniv', 1000),
                                normalize_categories=normalize_categories,
                            )
                            self._figures[fig['name']].register_spine_artist(art, draw_kwargs=x.get('draw_kwargs', {}))
                            self._artists.append(art)

    def _add_binned_covariance_systematics(self) -> None:
        """
        Build the `[[analysis.binned_covariance_systematic]]` entries.

        Each entry is either
          - a dial: a fractional covariance in bins of `bin_variable` (binning
            from the GUNDAM-format `binning_file`), computed from the multisim
            universes of `dial` in `dial_tree` of `source_file` exactly like
            calc_geant4_covariance.py, then propagated to `target_sample` by
            throwing p ~ N(1, cov) and weighting each event by p[its bin]; or
          - a combination: `combine = [names...]` of entries defined above it,
            summed as independent systematics (Systematic.combine).
        """
        specs = self._config['analysis'].get('binned_covariance_systematic', [])
        for spec in specs:
            name = spec['name']
            target = self._samples.get(spec.get('target_sample'))
            if target is None:
                raise ConfigException(f"binned_covariance_systematic '{name}': target_sample '{spec.get('target_sample')}' is not a sample.")
            if 'combine' in spec:
                missing = [n for n in spec['combine'] if n not in target._systematics]
                if missing:
                    raise ConfigException(f"binned_covariance_systematic '{name}': cannot combine {missing}; define them first.")
                syst = Systematic.combine([target._systematics[n] for n in spec['combine']], name, spec.get('label', None))
            else:
                var_name, edges = read_gundam_binning(spec['binning_file'])
                bin_variable = spec.get('bin_variable', var_name)
                if bin_variable != var_name:
                    raise ConfigException(f"binned_covariance_systematic '{name}': bin_variable '{bin_variable}' but {spec['binning_file']} bins '{var_name}'.")
                frac_cov, _, _ = g4_fractional_covariance(
                    spec['source_file'], spec['source_tree'], spec['dial_tree'], spec['dial'],
                    bin_variable, edges, spec.get('weight_branch', 'ppfx_cv_weight'))
                syst = BinnedCovarianceSystematic(name, spec.get('label', None), bin_variable, edges, frac_cov,
                                                  nthrows=spec.get('nthrows', 1000), seed=spec.get('seed', 1))
                for v in self._variables.values():
                    syst.register_variable(v)
                cv_weights = None
                if getattr(target, '_weight_branch', None) is not None and target._weight_branch in target._data.columns:
                    cv_weights = target._data[target._weight_branch].to_numpy()
                syst.process(target, target._presel_mask, cv_weights=cv_weights)
            target._systematics[name] = syst
            print(f"Added binned-covariance systematic '{name}' to sample '{target._name}'.")

    def _resolve_category_groups(self, group_setting, artist_type, fig_name, key='groups') -> dict:
        """
        Resolve a list of group entries (as given in a TOML artist block,
        e.g. via `groups` or `normalize_to`) into a `{raw_category: label}`
        dict, i.e. the same shape as `self._categories` but restricted to
        the requested categories.

        Each entry in `group_setting` may be given as either:
          - the category label string, which must match an entry in
            `category_labels` exactly. This is fragile for LaTeX-heavy
            labels (e.g. '$\\nu_{e}$ Signal'), since TOML string escaping
            can silently produce a string that doesn't match, or a typo
            can too -- and previously that failed silently (an empty
            dict, i.e. a blank plot or a nonsensical normalization).
          - an integer, interpreted as the 0-based index into
            `category_assignment`/`category_labels` (i.e. its position in
            those lists). This sidesteps label spelling/escaping entirely.

        An empty/falsy `group_setting` resolves to every category (a copy
        of `self._categories`). Any entry that fails to match a category
        raises `ConfigException` immediately instead of silently producing
        an empty/blank result.

        Parameters
        ----------
        group_setting : list
            The raw `groups`/`normalize_to` value from the TOML artist
            block.
        artist_type : str
            The artist's `type`, used only for error messages.
        fig_name : str
            The enclosing figure's `name`, used only for error messages.
        key : str
            The TOML key this value came from (`'groups'` or
            `'normalize_to'`), used only for error messages.

        Returns
        -------
        dict
            `{raw_category: label}`, restricted to the requested groups.
        """
        if not group_setting:
            return self._categories.copy()

        restrict_categories = {}
        category_labels = self._config['analysis']['category_labels']
        for g in group_setting:
            if isinstance(g, bool):
                raise ConfigException(
                    f"Invalid '{key}' entry {g!r} for a '{artist_type}' artist "
                    f"in figure '{fig_name}'. Expected a category label string "
                    f"(matching 'category_labels') or an integer index into it."
                )
            elif isinstance(g, int):
                if not (0 <= g < len(category_labels)):
                    raise ConfigException(
                        f"'{key}' index {g} is out of range for a '{artist_type}' "
                        f"artist in figure '{fig_name}'; 'category_labels' has "
                        f"{len(category_labels)} entries (valid indices: "
                        f"0-{len(category_labels) - 1})."
                    )
                label = category_labels[g]
            else:
                label = g
            matched = {k: v for k, v in self._categories.items() if v == label}
            if not matched:
                raise ConfigException(
                    f"'{key}' entry {g!r} for a '{artist_type}' artist in figure "
                    f"'{fig_name}' did not match any entry in category_labels "
                    f"{category_labels}. Check spelling/escaping, or use the integer "
                    f"index into category_labels instead."
                )
            restrict_categories.update(matched)
        return restrict_categories

    def override_exposure(self, sample_name, exposure, exposure_type='pot') -> None:
        """
        Overrides the exposure for the given sample. This is useful for
        setting the exposure for samples for which the exposure is not
        valid. The exposure type can be either 'pot' or 'livetime'. It
        is not recommended to use this method unless the exposure is
        known to be incorrect.
        
        Parameters
        ----------
        sample_name : str
            The name of the sample to override.
        exposure : float
            The exposure to set for the sample.
        exposure_type : str
            The type of exposure to set. This can be either 'pot' or
            'livetime'. The default is 'pot'.
        
        Returns
        -------
        None.
        """
        if sample_name not in self._samples.keys():
            raise ConfigException(f"Sample '{sample_name}' not found in sample list when attempting to override exposure. Please check the sample configuration block in the TOML file ('{self._toml_path}').")
        self._samples[sample_name].override_exposure(exposure, exposure_type)

    def run(self, close_figs=True) -> None:
        """
        Runs the analysis on the samples.

        Parameters
        ----------
        close_figs : bool
            Whether to close the figures after saving them. The default
            is True. This is a useful toggle between two use cases:
            interactive mode (False) and batch mode (True).

        Returns
        -------
        None.
        """
        if self._config['analysis']['ordinate_sample'] not in self._samples.keys():
            raise ConfigException(f"Ordinate sample '{self._config['analysis']['ordinate_sample']}' not found in sample list. Please check the sample configuration block (table='samples') in the TOML file ('{self._toml_path}').")
        ordinate = self._samples[self._config['analysis']['ordinate_sample']]
        for s in self._samples.values():
            s.set_weight(target=ordinate)

        for artist in self._artists:
            for sample in self._samples.values():
                artist.add_sample(sample, sample==ordinate)

        # Check if the output path exists. If not, create it.
        if not os.path.exists(self._output_path):
            os.makedirs(self._output_path)
        for figname, figure in self._figures.items():
            figure.create()
            figure.figure.savefig(f"{self._output_path}/{figname}.png")
            if close_figs:
                figure.close()

    def run_interactively(self, figure) -> SpineFigure:
        """
        Runs the analysis on the samples and creates the figure. This
        method is useful for interactive plotting in a Jupyter notebook.

        Parameters
        ----------
        figure : str
            The name of the figure to create.
        
        Returns
        -------
        SpineFigure
            The figure object.
        """
        if self._config['analysis']['ordinate_sample'] not in self._samples.keys():
            raise ConfigException(f"Ordinate sample '{self._config['analysis']['ordinate_sample']}' not found in sample list. Please check the sample configuration block (table='samples') in the TOML file ('{self._toml_path}').")
        ordinate = self._samples[self._config['analysis']['ordinate_sample']]
        for s in self._samples.values():
            s.set_weight(target=ordinate)

        for artist in self._figures[figure]._artists:
            for sample in self._samples.values():
                artist.add_sample(sample, sample==ordinate)

        self._figures[figure].create()
        return self._figures[figure].figure

    @staticmethod
    def handle_include(config, table):
        """
        Handles the inclusion of other configuration files in the main
        configuration file. The include directive may also contain some
        other optional fields which correspond to specific actions:

        - choose: a dictionary of key-value pairs where the key is the
        name of a table and the value is a list of corresponding sub-
        tables to include.

        Parameters
        ----------
        config : dict
            The configuration dictionary to update.
        table : dict
            The block representing the include directive.
        
        Returns
        -------
        None.
        """
        with open(table['file'], 'r') as f:
            c = toml.load(f)
            if 'choose' in table.keys():
                for key, value in table['choose'].items():
                    if key in config.keys():
                        config[key].update({k: c[key][k] for k in value})
                    else:
                        config[key] = {v: c[key][v] for v in value}
            else:
                for key, value in c.items():
                    if key not in config:
                        config[key] = value
                    elif isinstance(config[key], dict) and isinstance(value, dict):
                        config[key].update(value)
                    elif isinstance(config[key], list) and isinstance(value, list):
                        config[key].extend(value)
                    else:
                        raise TypeError(
                            f"Include merge type mismatch for key '{key}': "
                            f"{type(config[key]).__name__} vs {type(value).__name__}"
                        )
