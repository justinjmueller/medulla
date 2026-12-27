import numpy as np
from scipy.stats import binom, beta
import pandas as pd
import matplotlib.pyplot as plt

from artists import SpineArtist
from style import Style
from variable import Variable
from utilities import mark_pot, mark_preliminary

class SpineEfficiency(SpineArtist):
    """
    A class designed to encapsulate the calculation of the efficiency
    of the selection as a function of the specified variable. The method
    employed is a Bayesian approach, where the true efficiency is assumed
    to be a binomial random variable with a uniform prior. The posterior
    distribution is then calculated using the binomial likelihood and the
    prior. 

    Attributes
    ----------
    _title : str
        The title of the artist. This will be placed at the top of the
        axis assigned to the artist.
    _xrange : tuple
        The range of the x-axis. If None, the range is taken from the
        Variable object.
    _xtitle : str
        The title of the x-axis. If None, the title is taken from the
        Variable object.
    _variable : Variable
        The variable to calculate the efficiency with respect to.
    _samples : list
        A list of samples to use in the calculation of the efficiency.
    _categories : dict
        A dictionary mapping the category key to the category name.
    _cuts : dict
        A dictionary mapping the cut key to the cut label.
    _show_option : str
        The option to use when showing the artist.
    _npts : int
        The number of points to use when calculating the efficiency.
    _posteriors : dict
        A dictionary containing the posterior distributions for the
        efficiency calculation.
    _totals : dict
        A dictionary containing the total number of events in each bin
        of the variable.
    _successes : dict
        A dictionary containing the number of successful events in each
        bin of the variable.
    """
    def __init__(self, variable, categories, cuts, title,
                 xrange=None, xtitle=None, show_option='table',
                 npts=1e6):
        """
        Parameters
        ----------
        variable : Variable
            The variable to calculate the efficiency with respect to.
        categories : dict
            A dictionary mapping the category key to the category name.
        cuts : dict
            A dictionary mapping the cut key to the cut label.
        title : str
            The title of the artist.
        xrange : tuple, optional
            The range of the x-axis. If None, the range is taken from
            the Variable object. The default is None.
        xtitle : str, optional
            The title of the x-axis. If None, the title is taken from
            the Variable object. The default is None.
        show_option : str, optional
            The option to use when showing the artist. The default is
            'table.'
        npts : int, optional
            The number of points to use when calculating the efficiency.
            The default is 1e6.
        """
        super().__init__(title)
        self._xrange = xrange
        self._xtitle = xtitle
        self._variable = variable
        self._samples = list()
        self._categories = categories
        self._cuts = cuts
        self._show_option = show_option
        self._npts = int(npts)
        self._posteriors = dict()
        self._totals = dict()
        self._successes = dict()
        self._unbinned_totals = dict()
        self._unbinned_successes = dict()
        self._selected_counts = dict()

    def draw(self, ax, show_option, percentage=True, show_seqeff=True,
             show_unseqeff=True, show_purity=False, yrange=None, npts=1e6, style=None,
             logx=False, logy=False):
        """
        Draw the artist on the given axis.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axis to draw the artist on.
        show_option : str, optional
            The option to use when showing the artist. The default is
            None. This is intended to be used in cases where the artist
            can be shown in different ways (e.g. 2D vs projection of 2D
            down to 1D).
        percentage : bool, optional
            A flag to indicate if the efficiency should be displayed
            as a percentage. The default is True.
        show_seqeff : bool, optional
            A flag to indicate if the sequential (cumulative)
            efficiency should be shown. The default is True.
        show_unseqeff : bool, optional
            A flag to indicate if the unsequential (single-cut)
            efficiency should be shown. The default is True.
        show_purity : bool, optional
            A flag to indicate if the purity should be shown in the
            efficiency table. The default is False.
        yrange : tuple, optional
            The range of the y-axis. The default is None.
        npts : int, optional
            The number of points to use when calculating the efficiency.
            The default is 1e6.
        style : Style, optional
            The style to use when drawing the artist. The default is
            None. This is intended to be used in cases where the artist
            has some configurable style options.
        logx : bool, optional
            A flag to indicate if the x-axis should be logarithmic.
            The default is False.
        logy : bool, optional
            A flag to indicate if the y-axis should be logarithmic.
            The default is False.

        Returns
        -------
        None.
        """
        ax.set_title(self._title)

        # Get a list of the groups, while respecting the order of the
        # groups as they are configured in the analysis block. It is
        # possible that duplicates exist (multiple categories within
        # the same group), so care must be taken to ensure that the
        # groups are unique AND in the correct order.
        groups = list()
        for category in self._categories.values():
            if category not in groups:
                groups.append(category)

        if show_option == 'table':
            # Lambda formatter to round the values to two decimal
            # places, display as percentage (if toggled), and add super
            # and subscripts for the error values.
            if percentage:
                formatter = lambda x,y,z: rf'${100*x:.2f}^{{\ +{100*y:.2f}}}_{{\ -{100*z:.2f}}}$'
                diff_key = 'Differential\nEfficiency [%]'
                cumu_key = 'Cumulative\nEfficiency [%]'
                purity_key = 'Purity [%]'
            else:
                formatter = lambda x,y,z: rf'${x:.2f}^{{\ +{y:.2e}}}_{{\ -{z:.2e}}}$'
                diff_key = 'Differential\nEfficiency'
                cumu_key = 'Cumulative\nEfficiency'
                purity_key = 'Purity'

            # Clear up the axis because we are going to draw a table
            # on it (no need for any other plot elements).
            ax.axis('off')

            # Create the table data.
            results = pd.DataFrame({r'   ': list(), r'Cut': list(), r'Efficiency [%]': list(), r'Cumulative [%]': list()})
            group_endpoint = dict()

            # Loop over the groups requested in the plot.
            for group in groups:
                # Extract the cv, msigma, and psigma values for the
                # group.
                _, cv, msigma, psigma = self.reduce(group, significance=0.6827)
                _, pur_cv, pur_msigma, pur_psigma = self.calculate_purity(group, significance=0.6827)

                seq = lambda x : [v for k, v in x.items() if 'unbinned_seq_' in k and 'unseq' not in k]
                unseq = lambda x : [v for k, v in x.items() if 'unbinned_unseq_' in k]
                purity_seq = lambda x: [v for k, v in x.items() if 'purity_seq_' in k]

                entry = {   r'   ': [group,] + [r'' for _ in range(1, len(self._cuts))],
                            r'Cut': self._cuts.values(),
                            diff_key: [formatter(x,y,z) for x,y,z in zip(unseq(cv), unseq(psigma), unseq(msigma))],
                            cumu_key: [formatter(x,y,z) for x,y,z in zip(seq(cv), seq(psigma), seq(msigma))] }
                if show_purity:
                    entry[purity_key] = [formatter(x,y,z) for x,y,z in zip(
                        purity_seq(pur_cv), purity_seq(pur_psigma), purity_seq(pur_msigma))]
                results = pd.concat([results, pd.DataFrame(entry)])
                group_endpoint[group] = len(results)

            # Trim the table to only show the columns that are
            # requested by the user.
            cols = [r'   ', r'Cut',] if len(groups) > 1 else [r'Cut',]
            if show_unseqeff:
                cols.append(diff_key)
            if show_seqeff:
                cols.append(cumu_key)
            if show_purity:
                cols.append(purity_key)
            results = results[cols]

            # Rename "Cumulative" to "Efficiency" if it is the only
            # efficiency to show.
            if show_seqeff and not show_unseqeff:
                results.rename(columns={cumu_key : 'Efficiency [%]' if percentage else 'Efficiency'}, inplace=True)
            
            table_data = [results.columns.to_list()] + results.values.tolist()
            table = ax.table(cellText=table_data, colLabels=None, loc='center', cellLoc='center', edges='T')
            table.scale(1, 2.75)
            for i in range(2, len(table_data)):
                if i == len(table_data) - 1:
                    for j in range(len(table_data[i])):
                        table[i, j].visible_edges = 'B'
                else:
                    for j in range(len(table_data[i])):
                        table[i, j].visible_edges = 'open'
                    if i in group_endpoint.values():
                        table[i, 0].visible_edges = 'B'

            def calc_bbox_yext(obj):
                figure = plt.gcf()
                bbox = obj.get_window_extent(renderer=figure.canvas.get_renderer())
                p0, p1 = figure.transFigure.inverted().transform(bbox)
                return p1[1] - p0[1]

            scale = 2.75
            while calc_bbox_yext(table) > 0.92:
                table.scale(1, 1/scale)
                scale -= 0.05
                table.scale(1, scale)
            if scale < 2.0:
                print(f'Warning: Table with title `{self._title}` is too large to fit on the figure (scale = {scale:.2f}). Consider extending the figure vertically.')

            # Mark the POT and preliminary information on the plot.
            if style.mark_pot:
                mark_pot(ax, self._exposure, style.mark_pot_horizontal, vadj=0.1)
            if style.mark_preliminary is not None:
                mark_preliminary(ax, style.mark_preliminary, vadj=0.1)

        elif show_option == 'differential':
            # Lambda formatter to round the values to two decimal
            # places, and display as percentage if toggled.
            if percentage:
                fmt = lambda x : 100*x
            else:
                fmt = lambda x : x

            # For clarity, this artist will only draw either the
            # sequential or the non-sequential efficiency. The
            # configuration file technically has a toggle for both,
            # but if both are requested, the artist will only draw the
            # sequential efficiency. The default is to draw the
            # sequential efficiency.
            if show_seqeff:
                key_base = 'binned_seq_'
            elif show_unseqeff:
                key_base = 'binned_unseq_'
            else:
                key_base = 'binned_seq_'

            # Note: if the user requests a differential plot, the
            # clarity of the plot is highly dependent on the number
            # of groups requested. If the number of groups is one,
            # it makes sense to denote the difference between cuts
            # with different colors. However, if the number of groups
            # is greater than one, it is better to color the groups
            # differently and denote the difference between cuts with
            # different marker styles. This can get a little messy,
            # but this gives the best "default" setting while leaving
            # the user the flexibility (and the responsibility) to 
            # ensure that the plot is clear and understandable.
            if len(groups) == 1:
                for ci, (cut, cutname) in enumerate(self._cuts.items()):
                    _, cv, msigma, psigma = self.reduce(groups[0], significance=0.6827)
                    ax.errorbar(self._variable._bin_centers[groups[0]], fmt(cv[f'{key_base}{cut}']),
                                xerr=self._variable._bin_widths[groups[0]] / 2.0,
                                yerr=[  fmt(msigma[f'{key_base}{cut}']),
                                        fmt(psigma[f'{key_base}{cut}'])],
                                fmt='o', color=style.get_color(ci), label=cutname)
            else:
                for gi, group in enumerate(groups):
                    for ci, (cut, cutname) in enumerate(self._cuts.items()):
                        _, cv, msigma, psigma = self.reduce(group, significance=0.6827)
                        ax.errorbar(self._variable._bin_centers[group], fmt(cv[f'{key_base}{cut}']),
                                    xerr=self._variable._bin_widths[group] / 2.0,
                                    yerr=[  fmt(msigma[f'{key_base}{cut}']),
                                            fmt(psigma[f'{key_base}{cut}'])],
                                    fmt=style.get_marker(ci), color=style.get_color(gi),
                                    label=f'{group} : {cutname}')

            ax.set_xlabel(self._variable._xlabel if self._xtitle is None else self._xtitle)
            ax.set_ylabel('Efficiency [%]' if percentage else 'Efficiency')
            ax.set_xlim(self._variable._range if self._xrange is None else self._xrange)
            if yrange is not None:
                ax.set_ylim(yrange)

            # Set the axis to be logarithmic if requested.
            if logx:
                # Modify the x-axis limits to ensure that the lower limit
                # is greater than zero. The lower edge needs to be at least
                # 3 orders of magnitude less than the maximum value in the
                # plot.
                xr = self._variable._range if self._xrange is None else self._xrange
                if xr == 0:    
                    xhigh_exporder = np.floor(np.log10(xr[1]))
                    xlow = xhigh_exporder - 3
                    ax.set_xlim(10**xlow, xr[1])
                ax.set_xscale('log')
            if logy:
                ax.set_yscale('log')

            ax.legend()

            # Mark the POT and preliminary information on the plot.
            if style.scilimits:
                ax.ticklabel_format(axis='y', scilimits=style.scilimits)
            if style.mark_pot:
                mark_pot(ax, self._exposure, style.mark_pot_horizontal)
            if style.mark_preliminary is not None:
                mark_preliminary(ax, style.mark_preliminary, hadj=0.035 if style.scilimits is not None else 0)

    def add_sample(self, sample, is_ordinate):
        """
        Add a sample to the efficiency calculation. The calculation of 
        the efficiency uses a Bayesian approach, where the true
        efficiency is assumed to be a binomial random variable with a
        uniform prior. The posterior distribution is then calculated
        using the binomial likelihood and the prior. The nature of this
        calculation means that it can be performed on a sample-by-sample
        (and category-by-category) basis, which is why the sample is
        processed individually.

        Parameters
        ----------
        sample : Sample
            The sample to add to the efficiency calculation.
        is_ordinate : bool
            A flag to indicate if the sample is the ordinate sample.

        Returns
        -------
        None.
        """
        super().add_sample(sample, is_ordinate)
        self._samples.append(sample)

        # Calculate the efficiency for the sample
        self.calculate(sample)

    @staticmethod
    def multiply_posteriors(pos0, pos1):
        """
        Update the first posterior with the product of the two
        posterior distributions. This is a simple process, but it is
        important to normalize the posterior distribution after the
        multiplication. Additionally, the method is designed to handle
        both 1D and 2D posterior distributions (i.e. the method can
        handle both unbinned and binned efficiency calculations).

        Parameters
        ----------
        pos0 : np.ndarray
            The first posterior distribution.
        pos1 : np.ndarray
            The second posterior distribution.
        group0 : str
            The name of the first group, which is used to identify the
            posterior distribution if an exception is raised.
        group1 : str
            The name of the second group, which is used to identify the
            posterior distribution if an exception is raised.
        
        Returns
        -------
        pos : np.ndarray
            The product of the two posterior distributions.
        """
        pos = pos0*pos1
        if len(pos.shape) == 1:
            pos /= np.sum(pos)
        else:
            pos /= np.sum(pos, axis=-1)[:, np.newaxis]
                
        return pos

    def calculate(self, sample, significance=0.6827):
        """
        Calculate the efficiency of the selection on the sample as a
        function of the variable of interest. The method employed is a
        Bayesian approach, where the true efficiency is assumed to be a
        binomial random variable with a uniform prior. The posterior
        distribution is then calculated using the binomial likelihood
        and the prior. The nature of this calculation means that it can
        be performed on a sample-by-sample (and category-by-category)
        basis, which is why each category within the sample is processed
        individually.

        Parameters
        ----------
        sample : Sample
            The sample to calculate the efficiency for.
        significance : float, optional
            The significance level to use when calculating the
            efficiency. The default is 0.6827.

        Returns
        -------
        None.
        """
        # Get the data for the binning variable and the configured
        # cuts. The data is returned as a dictionary with the key
        # being the category and the value consisting of the variable
        # and the cuts.
        data, _ = sample.get_data([self._variable._key, *self._cuts.keys()], with_mask=self._variable.mask)
        for category, values in data.items():
            if category not in self._categories:
                continue
            group_name = self._categories[category]

            if group_name not in self._unbinned_totals:
                self._unbinned_totals[group_name] = 0
                self._unbinned_successes[group_name] = {f'unbinned_seq_{c}': 0 for c in self._cuts.keys()}
                self._unbinned_successes[group_name].update({f'unbinned_unseq_{c}': 0 for c in self._cuts.keys()})
                self._totals[group_name] = np.zeros(self._variable._nbins)
                if self._show_option == 'differential':
                    self._successes[group_name] = {f'binned_seq_{c}': np.zeros(self._variable._nbins) for c in self._cuts.keys()}
                    self._successes[group_name].update({f'binned_unseq_{c}': np.zeros(self._variable._nbins) for c in self._cuts.keys()})

            bin_edges = self._variable._bin_edges[group_name]
            total = len(values[0])
            self._unbinned_totals[group_name] += total

            # Calculate the total for each bin
            indices = np.digitize(values[0], bin_edges, right=False)
            self._totals[group_name] += np.bincount(indices, minlength=len(bin_edges)+1)[1:-1]

            cut_masks = [(v.to_numpy() == 1) for v in values[1:]]
            for ci, (cut, cutname) in enumerate(self._cuts.items()):
                seq_mask = np.all(cut_masks[:ci+1], axis=0)
                unseq_mask = cut_masks[ci]

                # Sequential cuts (unbinned)
                seq_success = int(np.sum(seq_mask))
                self._unbinned_successes[group_name][f'unbinned_seq_{cut}'] += seq_success

                # Track selected counts per group/category for purity calculation
                if group_name not in self._selected_counts:
                    self._selected_counts[group_name] = {}
                if category not in self._selected_counts[group_name]:
                    self._selected_counts[group_name][category] = {f'seq_{c}': 0 for c in self._cuts.keys()}
                self._selected_counts[group_name][category][f'seq_{cut}'] += seq_success

                # Non-sequential cuts (unbinned)
                unseq_success = int(np.sum(unseq_mask))
                self._unbinned_successes[group_name][f'unbinned_unseq_{cut}'] += unseq_success

                # If the show option is set to 'differential', accumulate
                # the binned successes.
                if self._show_option == 'differential':
                    indices = np.digitize(values[0][seq_mask], bin_edges, right=False)
                    self._successes[group_name][f'binned_seq_{cut}'] += np.bincount(indices, minlength=len(bin_edges)+1)[1:-1]

                    indices = np.digitize(values[0][unseq_mask], bin_edges, right=False)
                    self._successes[group_name][f'binned_unseq_{cut}'] += np.bincount(indices, minlength=len(bin_edges)+1)[1:-1]

    def reduce(self, group, significance=0.6827):
        """
        Reduce the efficiency calculation to the final result (i.e.
        the central value and errors). This calculation sensibly
        treats the unbinned and binned efficiencies in the correct
        way: namely, the calculation preserves the shape of the
        unbinned and binned efficiencies. This is important for the
        usages downstream in the draw function.

        Parameters
        ----------
        group : str
            The key corresponding to the group of efficiencies to
            reduce.
        significance : float, optional
            The significance level to use when calculating the
            efficiency. The default is 0.6827.

        Returns
        -------
        final_posteriors : dict
            A dictionary containing the final efficiency posteriors
            for the requested group.
        cv : dict
            A dictionary containing the central value of the
            efficiency for the requested group.
        msigma : dict
            A dictionary containing the negative error on the
            efficiency for the requested group.
        psigma : dict
            A dictionary containing the positive error on the
            efficiency for the requested group.

        Raises
        ------
        ValueError
            If the group is not in the list of groups configured
            in the analysis block.
        """
        if group not in self._unbinned_totals:
            raise ValueError(f"Group '{group}' not in the list of groups configured in the analysis block!")

        cv = {}
        msigma = {}
        psigma = {}
        sig = [0.5 - significance / 2.0, 0.5 + significance / 2.0]

        # Exact Beta(k + 1, n - k + 1) posterior under a uniform Beta(1, 1) prior
        # (avoids grid discretization and binomial PMF underflow at large N).
        n_unbinned = self._unbinned_totals[group]
        for key, k in self._unbinned_successes[group].items():
            eff = float(k) / float(n_unbinned) if n_unbinned > 0 else 0.0
            lo = float(beta.ppf(sig[0], k + 1, n_unbinned - k + 1))
            hi = float(beta.ppf(sig[1], k + 1, n_unbinned - k + 1))
            cv[key] = eff
            msigma[key] = max(0.0, eff - lo)
            psigma[key] = max(0.0, hi - eff)

        if self._show_option == 'differential' and group in self._successes:
            n_binned = self._totals[group]
            for key, k_arr in self._successes[group].items():
                eff = np.divide(k_arr, n_binned, out=np.zeros_like(k_arr, dtype=float), where=n_binned > 0)
                lo = beta.ppf(sig[0], k_arr + 1, n_binned - k_arr + 1)
                hi = beta.ppf(sig[1], k_arr + 1, n_binned - k_arr + 1)
                cv[key] = eff
                msigma[key] = np.maximum(0.0, eff - lo)
                psigma[key] = np.maximum(0.0, hi - eff)

        return self._posteriors.get(group, {}), cv, msigma, psigma

    def calculate_purity(self, group, significance=0.6827):
        """
        Calculate purity for a given group.
        
        Purity = (events selected in group) / (total events selected in all groups)
        
        Parameters
        ----------
        group : str
            The name of the group to calculate purity for.
        significance : float, optional
            The significance level for uncertainty calculation. Default is 0.6827 (1 sigma).
        
        Returns
        -------
        tuple : (group, cv, msigma, psigma)
            Dictionaries with cut names as keys and purity values/uncertainties as values.
        """

        if group not in self._selected_counts:
            print(f"Warning: Group '{group}' not found in selected counts. Returning empty purity results.")
            return {}, {}, {}, {}

        cv = {}
        msigma = {}
        psigma = {}

        sig = [0.5 - significance/2.0, 0.5 + significance/2.0]

        # Precompute totals across all groups for each cut
        total_selected_all = {f'seq_{c}': 0 for c in self._cuts.keys()}
        for g, cats in self._selected_counts.items():
            for cat, cuts_dict in cats.items():
                for k, v in cuts_dict.items():
                    total_selected_all[k] = total_selected_all.get(k, 0) + int(v)

        # Sum selected in this group (group may contain multiple categories)
        group_selected = {f'seq_{c}': 0 for c in self._cuts.keys()}
        if group in self._selected_counts:
            for cat, cuts_dict in self._selected_counts[group].items():
                for k, v in cuts_dict.items():
                    group_selected[k] = group_selected.get(k, 0) + int(v)

        for cut in self._cuts.keys():
            key = f'seq_{cut}'
            n_group = group_selected.get(key, 0)
            n_total = total_selected_all.get(key, 0)

            if n_total == 0:
                cv[f'purity_{key}'] = 0.0
                msigma[f'purity_{key}'] = 0.0
                psigma[f'purity_{key}'] = 0.0
                continue

            purity = n_group / n_total
            cv[f'purity_{key}'] = purity

            # Bayesian uncertainty using Beta distribution
            n_background = n_total - n_group
            lower = beta.ppf(sig[0], n_group + 1, n_background + 1)
            upper = beta.ppf(sig[1], n_group + 1, n_background + 1)

            msigma[f'purity_{key}'] = purity - lower
            psigma[f'purity_{key}'] = upper - purity

        return group, cv, msigma, psigma
