import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from spectra import SpineSpectra
from style import Style
from variable import Variable
from systematic import Systematic
from utilities import mark_pot, mark_preliminary, draw_error_boxes

class SpineSpectra1D(SpineSpectra):
    """
    A class designed to encapsulate a single variable's spectrum for an
    ensemble of samples. This is a specialization of the SpineSpectra
    class that is intended to be used for 1D spectra. At its core, this
    is a simple histogram plot of a single variable.

    Attributes
    ----------
    _title : str
        The title of the spectrum. This will be placed at the top of
        the axis assigned to the artist.
    _xrange : tuple
        The range of the x-axis for the spectrum. This is a tuple of
        the lower and upper limits of the x-axis. If None, the range
        will be determined by the range set in the Variable object.
    _xtitle : str
        The label for the x-axis. If None, the label will be taken
        from the Variable object.
    _yrange : tuple, or float, optional
        If this is a tuple, it is the range of the y-axis for the
        spectrum. If this is a float, it will scale the maximum value
        of the histogram by this factor. If None, the range will be
        determined by the range of the histogram.
    _ytitle : str
        The label for the y-axis. If None, the label will be 'Candidates'.
    _variable : Variable
        The Variable object for the spectrum.
    _categories : dict
        A dictionary of the categories for the spectrum. This serves as
        a map between the category label in the input TTree and the
        category label for the spectrum (and therefore what is shown
        in a single legend entry).
    _colors : dict
        A dictionary of the colors for the categories in the spectrum.
        This serves as a map between the category label for the
        spectrum (value in the `_categories` dictionary) and the color
        to use for the histogram. The color can be any valid matplotlib
        color string or a cycle indicator (e.g. 'C0', 'C1', etc.).
    _plotdata : dict
        A dictionary of the data for the spectrum. This is a map between
        the category label for the spectrum and the histogram data for
        that category.
    """
    def __init__(self, variable, categories, colors, category_types,
                 title=None, xrange=None, xtitle=None,
                 yrange=None, ytitle=None) -> None:
        """
        Initializes the SpineSpectra1D.

        Parameters
        ----------
        variable : Variable
            The Variable object for the spectrum.
        categories : dict
            A dictionary of the categories for the spectrum. This
            serves as a map between the category label in the input
            TTree and the category label for the spectrum (and
            therefore what is shown in a single legend entry).
        colors : dict
            A dictionary of the colors for the categories in the
            spectrum. This serves as a map between the category label
            for the spectrum (value in the `_categories` dictionary)
            and the color to use for the histogram. The color can be
            any valid matplotlib color string or a cycle indicator
            (e.g. 'C0', 'C1', etc.).
        category_types : dict
            A dictionary of the types for the categories in the
            spectrum. This serves as a map between the category label
            for the spectrum (value in the `_categories` dictionary)
            and the type of plot to use for the histogram. The type
            should be either 'histogram' or 'scatter' to correspond to
            a stacked histogram or scatter plot, respectively.
        title : str, optional
            The title of the spectrum. This will be placed at the top
            of the axis assigned to the artist. The default is None.
        xrange : tuple, optional
            The range of the x-axis for the spectrum. This is a tuple
            of the lower and upper limits of the x-axis. If None, the
            range will be determined by the range set in the Variable
            object. The default is None.
        xtitle : str, optional
            The label for the x-axis. If None, the label will be taken
            from the Variable object. The default is None.
        yrange : tuple, or float, optional
            If this is a tuple, it is the range of the y-axis for the
            spectrum. If this is a float, it will scale the maximum
            value of the histogram by this factor. If None, the range
            will be determined by the range of the histogram. The
            default is None.
        ytitle : str, optional
            The label for the y-axis. If None, the label will be
            'Candidates'. The default is None.

        Returns
        -------
        None.
        """
        super().__init__([variable,], categories, colors, title,
                         xrange, xtitle, yrange, ytitle)
        self._variable = self._variables[0]
        self._category_types = category_types

    def add_sample(self, sample, is_ordinate) -> None:
        """
        Adds a sample to the SpineSpectra1D object. The sample's data
        is extracted per category and stored for later plotting.
        Multiple samples may have overlapping categories, so the data
        is stored in a dictionary with the category as the key.

        Parameters
        ----------
        sample : Sample
            The sample to add to the SpineSpectra1D object.
        is_ordinate : bool
            A flag to indicate if the sample is the ordinate sample.

        Returns
        -------
        None.
        """
        super().add_sample(sample, is_ordinate)

        if self._plotdata is None:
            self._plotdata = {}
            self._binedges = {}
            self._onebincount = {}
        data, weights = sample.get_data([self._variable._key,], with_mask=self._variable.mask)
        for category, values in data.items():
            values = values[0]
            if category not in self._categories.keys():
                continue
            if self._categories[category] not in self._plotdata:
                self._plotdata[self._categories[category]] = np.zeros(self._variable._nbins)
                self._onebincount[self._categories[category]] = 0
            xr = self._variable._range if self._xrange is None else self._xrange
            # Use either uniform bins or customized bins
            h = np.histogram(values, 
                bins=self._variable._nbins if self._variable._custom_bins is None else self._variable._custom_bins ,
                range=xr, weights=weights[category])
            self._onebincount[self._categories[category]] += np.sum(weights[category])
            self._plotdata[self._categories[category]] += h[0]
            self._binedges[self._categories[category]] = h[1]

    def draw(self, ax, style, show_component_number=False,
             show_component_percentage=True, invert_stack_order=True,
             fit_type=None, logx=False, logy=False, normalize=True,
             draw_error=None, legend_kwargs=None,
             show_ratio=False, ratio_yrange=(0.25, 1.75),
             ratio_ylabel='Data / Pred.', vline=None) -> None:
        """
        Plots the data for the SpineSpectra1D object.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axis to draw the artist on.
        style : Style
            The style to use when drawing the artist. The default is
            None. This is intended to be used in cases where the artist
            has some configurable style options.
        show_component_number : bool
            A flag to indicate if the component number should be shown
            in the legend. The default is False.
        show_component_percentage : bool
            A flag to indicate if the component percentage should be
            shown in the legend. The default is False.
        invert_stack_order : bool
            A flag to indicate if the stack order in the legend should
            be inverted. The default is False.
        fit_type : str
            The type of fit to perform on the data. The default is
            None, which will not perform any fit. The options are:
                'crystal_ball' - Perform a Crystal Ball fit on the data.
                'double_crystal_ball' - Perform a Double-Sided Crystal Ball fit on the data.
                'gaussian'     - Perform a Gaussian fit on the data.
        logx : bool
            A flag to indicate if the x-axis should be logarithmic.
            The default is False.
        logy : bool
            A flag to indicate if the y-axis should be logarithmic.
            The default is False.
        normalize : bool
            A flag to indicate if the histogram should be normalized
            to unity. The default is False.
        draw_error : str, optional
            Indicates the name of the Systematic object to use for
            drawing the error boxes. The default is None.

        Returns
        -------
        None.
        """
        if normalize is None:
            normalize = (fit_type is None)
        ax_ratio = getattr(ax, '_ratio_ax', None)
        
        xlab = self._variable._xlabel if self._xtitle is None else self._xtitle
        default_ylab = 'Candidates (Area Normalized)' if normalize else 'Candidates'
        ax.set_xlabel('' if ax_ratio is not None else xlab, fontsize=15)
        # ylab_kw = {'fontsize': 15} if (ax_ratio is not None and normalize and self._ytitle is None) else {}
        ax.set_ylabel(self._ytitle if self._ytitle is not None else default_ylab, fontsize=13)
        
        ax.set_xlim(*self._variable._range if self._xrange is None else self._xrange)
        ax.set_title(self._title)

        if self._plotdata is not None:
            labels, data = zip(*self._plotdata.items())
            colors = [self._colors[label] for label in labels]
            bincenters = [self._binedges[l][:-1] + np.diff(self._binedges[l]) / 2 for l in labels]
            binwidths = [np.diff(self._binedges[l]) for l in labels]
            xr = self._variable._range if self._xrange is None else self._xrange

            histogram_mask = [li for li, label in enumerate(labels) if self._category_types[label] == 'histogram']
            scatter_mask = [li for li, label in enumerate(labels) if self._category_types[label] == 'scatter']

            denominator = np.sum([self._onebincount[labels[i]] for i in histogram_mask])
            counts = [x for x in self._onebincount.values()]
            
            hist_data = np.sum([data[i] for i in histogram_mask], axis=0)
            hist_scale = 1.0 if not normalize else 1.0 / np.sum(hist_data)

            lkw = {**(getattr(style, 'legend_kwargs', None) or {}), **(legend_kwargs or {})}
            ncol = lkw.get('ncol', lkw.get('ncols', 1))
            separate_dscb_cols = (
                fit_type == 'double_sided_crystal_ball'
                and ncol >= 1 + 1 + len(scatter_mask)
            )
            fit_columns = []
            if fit_type is not None:
                # 1) Fit stacked prediction (MC + Offbeam), already area-normalized if normalize=True
                entries = super().fit_with_function(
                    ax, bincenters[histogram_mask[0]], hist_scale * hist_data,
                    self._binedges[labels[histogram_mask[0]]], fit_type, range=xr,
                    line_style='r-', label_prefix='Pred ',
                    add_to_legend=not separate_dscb_cols,
                )
                if separate_dscb_cols and entries:
                    fit_columns.append(entries)
                # 2) Also fit Onbeam Data if present!
                for si in scatter_mask:
                    raw_s = data[si]
                    s_scale = 1.0 if not normalize else 1.0 / np.sum(raw_s)
                    s_err = s_scale * np.sqrt(np.maximum(raw_s, 1.0))
                    entries = super().fit_with_function(
                        ax, bincenters[si], s_scale * raw_s,
                        self._binedges[labels[si]], fit_type, range=xr,
                        yerr=s_err, line_style='k--', label_prefix=f'{labels[si]} ',
                        add_to_legend=not separate_dscb_cols,
                    )
                    if separate_dscb_cols and entries:
                        fit_columns.append(entries)

            if show_component_number and show_component_percentage:
                hlabel = lambda x : f'{np.sum(x):.1f}, {np.sum(x)/denominator:.2%}'
                slabel = lambda x : f'{np.sum(x):.0f}'
                labels = [f'{label} ({hlabel(d) if li in histogram_mask else slabel(d)})' for li, (label, d) in enumerate(zip(labels, counts))]
            elif show_component_number:
                labels = [f'{label} ({np.sum(d):.1f})' for label, d in zip(labels, counts)]
            elif show_component_percentage:
                hlabel = lambda x : f'{np.sum(x)/denominator:.2%}'
                slabel = lambda x : f'{np.sum(x):.0f}'
                labels = [f'{label} ({hlabel(d) if li in histogram_mask else slabel(d)})' for li, (label, d) in enumerate(zip(labels, counts))]
                # labels = [f'{label} ({np.sum(d)/denominator:.1%})' if li in histogram_mask else label for li, (label, d) in enumerate(zip(labels, counts))]

            if invert_stack_order:
                reduce = lambda x : [x[i] for i in histogram_mask[::-1]]
            else:
                reduce = lambda x : [x[i] for i in histogram_mask]
            
            pred_raw = np.sum(reduce(data), axis=0)
            scale = 1.0 if not normalize else 1.0 / np.sum(reduce(data))
            # Use either uniform bins or customized bins
            ax.hist(reduce(bincenters), weights=[scale*x for x in reduce(data)], 
                    bins=self._variable._nbins if self._variable._custom_bins is None else self._variable._custom_bins,
                    range=xr, label=reduce(labels), color=reduce(colors), **style.plot_kwargs)
            if draw_error:
                systs = [s[draw_error] for s in self._systematics.values() if draw_error in s]
                cov = np.sum([s.get_covariance(self._variable._key) for s in systs], axis=0)
                x = reduce(bincenters)[0]
                y = scale * np.sum(reduce(data), axis=0)
                xerr = [x / 2 for x in binwidths[0]]
                scov = Systematic.transform_as(cov, scale if not normalize else np.sum(reduce(data), axis=0))
                yerr = np.sqrt(np.diag(scov))
                draw_error_boxes(ax, x, y, xerr, yerr, facecolor='gray', edgecolor='none', alpha=0.5, hatch='///')

            reduce = lambda x : [x[i] for i in scatter_mask]
            for i, label in enumerate(reduce(labels)):
                scale = 1.0 if not normalize else 1.0 / np.sum(data[scatter_mask[i]])
                ax.errorbar(bincenters[scatter_mask[i]], scale*data[scatter_mask[i]], yerr=scale*np.sqrt(data[scatter_mask[i]]), fmt='o', label=label, color=colors[scatter_mask[i]])
        
        lkw = {**(getattr(style, 'legend_kwargs', None) or {}), **(legend_kwargs or {})}
        h, l = ax.get_legend_handles_labels()
        if invert_stack_order:
            h, l = h[::-1], l[::-1]
        if draw_error:
            h.append(plt.Rectangle((0, 0), 1, 1, fc='gray', alpha=0.5, hatch='///'))
            l.append(systs[0].label)

        vline_cfg = None
        if vline is not None:
            vline_cfg = vline if isinstance(vline, dict) else {'x': vline}
            vline_style = {
                'color': vline_cfg.get('color', 'dimgray'),
                'linestyle': vline_cfg.get('linestyle', ':'),
                'linewidth': vline_cfg.get('linewidth', 1.5),
                'alpha': vline_cfg.get('alpha', 0.9),
            }
            vline_handle = ax.axvline(vline_cfg['x'], zorder=4, **vline_style)
            if vline_cfg.get('label'):
                h.append(vline_handle)
                l.append(vline_cfg['label'])

        if self._plotdata is not None and fit_columns:
            ncol = lkw.get('ncol', lkw.get('ncols', 1))
            base_cols = ncol - len(fit_columns)
            ordered_fit_cols = fit_columns[::-1] if invert_stack_order else fit_columns
            fit_nrows = max(len(col) for col in ordered_fit_cols)
            pad_entry = lambda: (Line2D([], [], linestyle='none'), '')
            fit_h, fit_l = [], []
            for col in ordered_fit_cols:
                col_h = [item[0] for item in col]
                col_l = [item[1] for item in col]
                while len(col_h) < fit_nrows:
                    ph, pl = pad_entry()
                    col_h.append(ph)
                    col_l.append(pl)
                fit_h.extend(col_h)
                fit_l.extend(col_l)

            fit_fontsize = lkw.get('fit_fontsize', None)
            base_lkw = {
                k: v for k, v in lkw.items()
                if k not in ('ncol', 'ncols', 'loc', 'fit_fontsize')
            }
            leg_main = ax.legend(h, l, ncol=base_cols, loc='upper left', **base_lkw)
            ax.add_artist(leg_main)
            fit_lkw = dict(base_lkw)
            if fit_fontsize is not None:
                fit_lkw['fontsize'] = fit_fontsize
            ax.legend(fit_h, fit_l, ncol=len(ordered_fit_cols), loc='upper right', **fit_lkw)
        else:
            clean_lkw = {k: v for k, v in lkw.items() if k != 'fit_fontsize'}
            ax.legend(h, l, **clean_lkw)

        if isinstance(self._yrange, (tuple, list)):
            ax.set_ylim(*self._yrange)
        elif isinstance(self._yrange, (int, float)):
            yl = ax.get_ylim()[1]
            ax.set_ylim(None, yl * self._yrange)

        # Set the axis to be logarithmic if requested.
        if logx:
            # Modify the x-axis limits to ensure that the lower limit
            # is greater than zero. The lower edge needs to be at least
            # 3 orders of magnitude less than the maximum value in the
            # plot.
            xr = self._variable._range if self._xrange is None else self._xrange
            if xr[0] == 0:    
                xhigh_exporder = np.floor(np.log10(xr[1]))
                xlow = xhigh_exporder - 3
                ax.set_xlim(10**xlow, xr[1])
            ax.set_xscale('log')
        if logy:
            ax.set_yscale('log')

        if ax_ratio is not None:
            ax.tick_params(axis='x', labelbottom=False)
            # ax_ratio.set_xlabel(xlab)
            ax_ratio.set_xlabel(xlab, fontsize=15)
            ax_ratio.set_ylabel(ratio_ylabel, fontsize=13)
            ax_ratio.set_xlim(*ax.get_xlim())
            if logx:
                ax_ratio.set_xscale('log')
            ax_ratio.axhline(1.0, color='black', lw=1.2, ls='--', zorder=1)
            if vline_cfg is not None:
                ax_ratio.axvline(vline_cfg['x'], zorder=1, **vline_style)
            
            if self._plotdata is not None:
                pred_disp = pred_raw if not normalize else (pred_raw / max(np.sum(pred_raw), 1e-30))
                pop = pred_disp > 0
                if draw_error and yerr is not None:
                    r_y = np.where(pop, 1.0, np.nan)
                    y_err = np.where(pop, yerr / np.maximum(pred_disp, 1e-30), np.nan)
                    draw_error_boxes(
                        ax_ratio, bincenters[0], r_y, [w / 2 for w in binwidths[0]], y_err,
                        facecolor='gray', edgecolor='none', alpha=0.5, hatch='///'
                        )
            for si in scatter_mask:
                s_arr = np.asarray(data[si], dtype=float)
                s_disp = s_arr if not normalize else (s_arr / np.sum(s_arr))
                s_err = np.sqrt(s_arr) if not normalize else (np.sqrt(s_arr) / np.sum(s_arr))
                valid_r = (pred_disp > 0) & (s_arr > 0)
                ax_ratio.errorbar(
                    bincenters[si][valid_r],
                    s_disp[valid_r] / pred_disp[valid_r],
                    yerr=s_err[valid_r] / pred_disp[valid_r],
                    fmt='o', markersize=5, color=colors[si], zorder=5,
                )
                # for si in scatter_mask:
                #     s_raw = data[si]
                #     s_disp = s_raw if not normalize else (s_raw / max(np.sum(s_raw), 1e-30))
                #     s_err = np.sqrt(s_raw) if not normalize else (np.sqrt(s_raw) / max(np.sum(s_raw), 1e-30))
                
            r_ymin, r_ymax = ratio_yrange
            ax_ratio.set_ylim(r_ymin, r_ymax)
            if tuple(ratio_yrange) == (0.25, 1.75):
                ax_ratio.set_yticks([0.5, 1.0, 1.5])
            else:
                yticks = [t for t in ax_ratio.get_yticks() if r_ymin <= t <= r_ymax - 0.08 * (r_ymax - r_ymin)]
                if yticks:
                    ax_ratio.set_yticks(yticks)
            ax_ratio.grid(True, axis='y', alpha=0.35)

        # hadj and vadj are used to adjust the position of the POT and
        # preliminary labels horizontally and vertically, respectively.
        # This is necessary to ensure that the labels do not overlap
        # with plot elements. The following logic is meant to capture
        # all cases where the labels might overlap with the plot.
        hadj = 0
        vadj = 0

        # The scilimits option cannot be used with a logarithmic y-axis.
        # The hadj value is adjusted to ensure that the POT label does
        # not overlap with the scientific notation placed above the
        # y-axis.
        if style.scilimits and not logy:
            ax.ticklabel_format(axis='y', scilimits=style.scilimits)
            hadj = 0.035

        # The vadj value is adjusted to ensure that the POT label does
        # not overlap with the top axis of the plot when the y-axis is
        # logarithmic.
        if logy:
            vadj = 0.1
        
        # Add the POT and preliminary labels to the plot.
        if style.mark_pot:
            mark_pot(ax, self._exposure, style.mark_pot_horizontal, vadj=vadj)
        if style.mark_preliminary is not None:
            mark_preliminary(ax, style.mark_preliminary, hadj=hadj, vadj=vadj)