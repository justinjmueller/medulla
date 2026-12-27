import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erf
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.collections import PatchCollection

from artists import SpineArtist
from style import Style
from variable import Variable

class SpineSpectra(SpineArtist):
    """
    A base class designed to encapsulate spectra for multiple variables
    in an ensemble of samples. Though intended for use with a
    collection of variables, this class is meant to be an abstraction
    representing a single plot instance or plot content on an axis. 

    Attributes
    ----------
    _title : str
        The title of the spectra. This will be placed at the top of the
        axis assigned to the spectra.
    _xrange : tuple
        The range of the x-axis for the spectra. This is a tuple of the
        form (xmin, xmax). If None, the range will be defaulted to the
        standard settings for the SpineSpectra.
    _xtitle : str
        The title of the x-axis for the spectra. If None, the title will
        be set to the default title for the SpineSpectra.
    _yrange : tuple, or float, optional
        If this is a tuple, it is the range of the y-axis for the
        spectrum. If this is a float, it will scale the maximum value
        of the histogram by this factor. If None, the range will be
        determined by the range of the histogram.
    _ytitle : str, optional
        The title of the y-axis for the spectra. If None, the title will
        be set to the default title for the SpineSpectra.
    _variables : list
        The list of Variable objects for the spectra.
    _categories : dict
        A dictionary of the categories for the spectra. This serves as
        a map between the category label in the input TTree and the
        category label for the aggregated data (and therefore what is
        shown in a single legend entry).
    _colors : dict
        A dictionary of the colors for the categories in the spectra.
        This serves as a map between the category label for the
        spectra (value in the `_categories` dictionary) and the color
        to use for the histogram. The color can be any valid matplotlib
        color string or a cycle indicator (e.g. 'C0', 'C1', etc.).
    _plotdata : dict
        A dictionary of the data for the spectra. This is a map between
        the category label for the spectra and the histogram data for
        that category.
    _binedges : dict
        A dictionary of the bin edges for the spectra. This is a map
        between the category label for the spectra and the bin edges
        for the histogram data for that category.
    _onebincount : dict
        A dictionary of the bin counts for the spectra. This is a map
        between the category label for the spectra and the bin counts
        for the histogram data for that category.
    _systematics : dict
        A dictionary containing the Systematic objects configured for
        each sample. The key is the sample name and the value is the
        list of Systematic objects for that sample.
    """
    def __init__(self, variables, categories, colors, title=None,
                 xrange=None, xtitle=None, yrange=None, ytitle=None) -> None:
        """
        Initializes the SpineSpectra object with the given kwargs.

        Parameters
        ----------
        variables : list
            The list of Variable objects for the spectra.
        categories : dict
            A dictionary of the categories for the spectra. This serves
            as a map between the category label in the input TTree and
            the category label for the aggregated data (and therefore
            what is shown in a single legend entry).
        colors : dict
            A dictionary of the colors for the categories in the spectra.
            This serves as a map between the category label for the
            spectra (value in the `_categories` dictionary) and the color
            to use for the histogram. The color can be any valid matplotlib
            color string or a cycle indicator (e.g. 'C0', 'C1', etc.).
        title : str, optional
            The title of the spectra. This will be placed at the top of
            the axis assigned to the spectra. The default is None.

        Returns
        -------
        None.
        """
        super().__init__(title)
        self._xrange = xrange
        self._xtitle = xtitle
        self._yrange = yrange
        self._ytitle = ytitle
        self._variables = variables
        self._categories = categories
        self._colors = colors
        self._plotdata = None
        self._binedges = None
        self._onebincount = None
        self._systematics = dict()

    def add_sample(self, sample, is_ordinate) -> None:
        """
        Adds a sample to the SpineSpectra object. The most basic form
        of this method is to save the exposure information from the
        ordinate sample.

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
        self._systematics[sample._name] = sample._systematics

    def fit_with_function(self, ax, bin_centers, data, bin_edges, fit_type,
                          range=(-1, 1), yerr=None, line_style='r-', label_prefix='',
                          add_to_legend=True):
        """
        Fit the data with a given function and plot the fit on the axis.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axis to plot the fit on.
        bin_centers : list
            The list of bin centers for the data.
        data : list
            The list of data values for the bins.
        bin_edges : list
            The list of bin edges for the data.
        fit_type : str
            The type of fit to perform on the data. The default is
            None, which will not perform any fit. The options are:
                'crystal_ball' - Perform a Crystal Ball fit on the data.
                'double_sided_crystal_ball' - Perform a double-sided Crystal Ball fit on the data.
                'gaussian'     - Perform a Gaussian fit on the data.
        range : tuple, optional
            The range to fit the data over. The default is (-1,1).

        Returns
        -------
        None.
        """
        if fit_type == 'mpv':
            # Find the bin with the maximum value
            max_index = np.argmax(data)
            mpv = bin_centers[max_index]
            ax.axvline(mpv, color='black', linestyle='--', label=f'MPV={mpv:.2f}')

        elif fit_type == 'percentile':
            # Find the 90th percentile
            cumulative = np.cumsum(data) / np.sum(data)
            percentile = np.interp(0.1, cumulative, bin_centers)
            ax.axvline(percentile, color='black', linestyle='--', label=f'90th Percentile={percentile:.2f}')

        elif fit_type == 'mpv_sigma':
            # Find the bin with the maximum value
            max_index = np.argmax(data)
            mpv = bin_centers[max_index]
            
            # Find the width
            sigma = np.sqrt(np.average((bin_centers - mpv)**2, weights=data))
            label = f'MPV={mpv:.2f}$\\pm${sigma:.2f}'

            ax.axvline(mpv, color='black', linestyle='--', label=label)
    
        elif fit_type == 'crystal_ball':
            # Crystal Ball fit
            # First, estimate the parameters "reasonably" well to avoid
            # the fit getting stuck in a weird place.
            cb_mean = np.average(bin_centers, weights=data)
            cb_sigma = np.sqrt(np.average((bin_centers - cb_mean)**2, weights=data))
            cb_norm = data * np.diff(bin_edges)
            cb_alpha = 1.5
            cb_n = 5
            initial_guess = [cb_alpha, cb_n, cb_mean, cb_sigma, np.sum(cb_norm)]
            popt, pcov = curve_fit(self.crystal_ball, bin_centers, data, p0=initial_guess)
            
            # Label with estimated parameters and +/- 1 sigma
            cb_label = f'Crystal Ball Fit\n'
            cb_label += f'$\\mu$={popt[2]:.2f}$\\pm${np.sqrt(pcov[2,2]):.2f}\n'
            cb_label += f'$\\sigma$={popt[3]:.2f}$\\pm${np.sqrt(pcov[3,3]):.2f}\n'
            cb_label += f'$\\alpha$={popt[0]:.2f}$\\pm${np.sqrt(pcov[0,0]):.2f}\n'
            cb_label += f'n={popt[1]:.2f}$\\pm${np.sqrt(pcov[1,1]):.2f}'
            
            # Plot the fit
            x = np.linspace(*range, 1000)
            ax.plot(x, self.crystal_ball(x, *popt), 'r-', label=cb_label)

        elif fit_type == 'double_sided_crystal_ball':
            y = np.asarray(data, dtype=float)
            bc = np.asarray(bin_centers, dtype=float)

            peak_idx = int(np.argmax(y))
            mu0 = float(bc[peak_idx])
            N0 = max(float(y[peak_idx]), 1e-12)  # Peak height, NOT integral!

            # Estimate core sigma near the peak so flat background doesn't inflate sigma0
            core_mask = y >= 0.25 * N0
            if np.sum(core_mask) >= 3:
                sigma0 = float(np.sqrt(np.average((bc[core_mask] - mu0)**2, weights=y[core_mask])))
            else:
                sigma0 = float(bc[-1] - bc[0]) * 0.04
            sigma0 = max(sigma0, float(np.min(np.diff(bc))) * 0.5)

            initial_guess = [mu0, sigma0, 1.0, 2.0, 2.0, 2.0, N0]
            bounds = (
                [bc[0], 1e-6, 0.1, 0.1, 0.2, 0.2, 0.0],
                [bc[-1], bc[-1] - bc[0], 10.0, 10.0, 50.0, 50.0, N0 * 5.0],
            )
            fit_kw = dict(p0=initial_guess, bounds=bounds, maxfev=20000)
            if yerr is not None:
                fit_kw['sigma'] = yerr
                fit_kw['absolute_sigma'] = True

            popt, pcov = curve_fit(self.double_sided_crystal_ball, bc, y, **fit_kw)
            perr = np.sqrt(np.diag(pcov))

            # Compact label (note: popt[3] = alpha_R, popt[4] = n_L!)
            cb_label = (
                f'{label_prefix}DSCB Fit\n'
                f'$\\mu$={popt[0]:.2f}$\\pm${perr[0]:.2f}, '
                f'$\\sigma$={popt[1]:.2f}$\\pm${perr[1]:.2f}\n'
                f'$\\alpha_L$={popt[2]:.2f}, $n_L$={popt[4]:.2f},\n '
                f'$\\alpha_R$={popt[3]:.2f}, $n_R$={popt[5]:.2f}'
            )

            x_fit = np.linspace(*range, 1000)
            y_fit = self.double_sided_crystal_ball(x_fit, *popt)
            (line,) = ax.plot(
                x_fit, y_fit, line_style, lw=1.8,
                label=cb_label if add_to_legend else '_nolegend_'
            )
            param_lines = [
                f'$\\mu$={popt[0]:.2f}$\\pm${perr[0]:.2f}',
                f'$\\sigma$={popt[1]:.2f}$\\pm${perr[1]:.2f}',
                f'$\\alpha_L$={popt[2]:.2f}',
                f'$n_L$={popt[4]:.2f}',
                f'$\\alpha_R$={popt[3]:.2f}',
                f'$n_R$={popt[5]:.2f}',
            ]
            entries = [(line, f'{label_prefix}DSCB Fit')] + [
                (Line2D([], [], linestyle='none'), p) for p in param_lines
            ]
            return entries
            
        # elif fit_type == 'double_sided_crystal_ball':
        #     # Double-sided Crystal Ball Fit with a gaussian core
        #     # First, estimate the parameters "reasonably" well to avoid
        #     # the fit getting stuck in a weird place.
        #     mu = np.average(bin_centers, weights=data)
        #     sigma = np.sqrt(np.average((bin_centers - mu)**2, weights=data))
        #     N = np.sum(data * np.diff(bin_edges))
        #     alpha_l = 1.5
        #     alpha_r = 1.5
        #     n_l = 2.3
        #     n_r = 2.3
        #     initial_guess = [mu, sigma, alpha_l, alpha_r, n_l, n_r, N]           
        #     popt, pcov = curve_fit(self.double_sided_crystal_ball, bin_centers, data, p0=initial_guess)
            
        #     # Label with estimated parameters and +/- 1 sigma
        #     cb_label = f'DS Crystal Ball Fit\n'
        #     cb_label += f'$\\mu$={popt[0]:.2f}$\\pm${np.sqrt(pcov[0,0]):.2f}\n'
        #     cb_label += f'$\\sigma$={popt[1]:.2f}$\\pm${np.sqrt(pcov[1,1]):.2f}\n'
        #     cb_label += f'$\\alpha_L$={popt[2]:.2f}$\\pm${np.sqrt(pcov[2,2]):.2f}\n'
        #     cb_label += f'$n_L$={popt[3]:.2f}$\\pm${np.sqrt(pcov[3,3]):.2f}\n'
        #     cb_label += f'$\\alpha_R$={popt[4]:.2f}$\\pm${np.sqrt(pcov[4,4]):.2f}\n'
        #     cb_label += f'$n_R$={popt[5]:.2f}$\\pm${np.sqrt(pcov[5,5]):.2f}\n'
        #     cb_label += f'N={popt[6]:.2f}$\\pm${np.sqrt(pcov[6,6]):.2f}'

        #     x_fit = np.linspace(*range, 1000)
        #     y_fit = self.double_sided_crystal_ball(x_fit, *popt)
        #     ax.plot(x_fit, y_fit, 'r-', label=cb_label)

        elif fit_type == 'crystal_ball_mxb':
            # Crystal Ball fit with a mx+b background
            # First, estimate the parameters "reasonably" well to avoid
            # the fit getting stuck in a weird place.
            cb_mean = np.average(bin_centers, weights=data)
            cb_sigma = np.sqrt(np.average((bin_centers - cb_mean)**2, weights=data))
            cb_norm = data * np.diff(bin_edges)
            cb_alpha = 1.5
            cb_n = 5
            m = 0
            b = np.sum(data) / len(data)
            initial_guess = [cb_alpha, cb_n, cb_mean, cb_sigma, np.sum(cb_norm), m, b]
            popt, pcov = curve_fit(self.crystal_ball_mxb, bin_centers, data, p0=initial_guess)
            print(popt)

            # Label with estimated parameters and +/- 1 sigma
            cb_label = f'Crystal Ball Fit\n'
            cb_label += f'$\\mu$={popt[2]:.2f}$\\pm${np.sqrt(pcov[2,2]):.2f}\n'
            cb_label += f'$\\sigma$={popt[3]:.2f}$\\pm${np.sqrt(pcov[3,3]):.2f}\n'
            cb_label += f'$\\alpha$={popt[0]:.2f}$\\pm${np.sqrt(pcov[0,0]):.2f}\n'
            cb_label += f'n={popt[1]:.2f}$\\pm${np.sqrt(pcov[1,1]):.2f}\n'
            cb_label += f'm={popt[5]:.2f}$\\pm${np.sqrt(pcov[5,5]):.2f}\n'
            cb_label += f'b={popt[6]:.2f}$\\pm${np.sqrt(pcov[6,6]):.2f}'

            # Plot the fit
            x = np.linspace(*range, 1000)
            ax.plot(x, self.crystal_ball_mxb(x, *popt), 'r-', label=cb_label)
        
        elif fit_type == 'gaussian':
            # Gaussian fit
            # First, estimate the parameters "reasonably" well to avoid
            # the fit getting stuck in a weird place. This fit can use
            # the "standard" Gaussian fit function within scipy.
            g_mean = np.average(bin_centers, weights=data)
            g_sigma = np.sqrt(np.average((bin_centers - g_mean)**2, weights=data))
            g_norm = data * np.diff(bin_edges)
            initial_guess = [g_mean, g_sigma, np.sum(g_norm)]
            popt, pcov = curve_fit(self.gaussian, bin_centers, data, p0=initial_guess)
            
            # Label with estimated parameters and +/- 1 sigma
            g_label = f'Gaussian Fit\n'
            g_label += f'$\\mu$={popt[0]:.2f}$\\pm${np.sqrt(pcov[0,0]):.2f}\n'
            g_label += f'$\\sigma$={popt[1]:.2f}$\\pm${np.sqrt(pcov[1,1]):.2f}'

            # Plot the fit
            x = np.linspace(*range, 1000)
            ax.plot(x, self.gaussian(x, *popt), 'r-', label=g_label)

    @staticmethod
    def crystal_ball(x, alpha, n, mean, sigma, N):
        """
        Crystal Ball probability density function.

        Parameters:
        -----------
        x : array-like
            Input values where the function is evaluated.
        alpha : float
            Parameter defining the point where the Gaussian core transitions to the power-law tail.
            (alpha > 0 typically)
        n : float
            Parameter that defines the power of the tail.
        mean : float
            Mean (peak location) of the Gaussian core.
        sigma : float
            Standard deviation (width) of the Gaussian core.
        N : float
            Normalization factor (area under the curve).

        Returns:
        --------
        array-like
            Function values evaluated at x.
        """
        x = np.array(x)
        z = (x - mean) / sigma
        
        # Define constants
        abs_alpha = np.abs(alpha)

        # Guard against invalid values
        if abs_alpha == 0 or n <= 0 or sigma <= 0:
            return np.full_like(x, np.nan)
        
        # Normalization factor
        A = (n / abs_alpha)**n * np.exp(-abs_alpha**2 / 2)
        B = n / abs_alpha - abs_alpha

        with np.errstate(divide='ignore', invalid='ignore'):
            # Gaussian core
            gaussian_core = np.exp(-z**2 / 2)

            # Power-law tail
            tail_argument = B - z
            tail = np.where(tail_argument > 0, A * tail_argument ** (-n), 0)

        # Piecewise function
        condition = z > -abs_alpha
        result = np.where(condition, gaussian_core, tail)

        # Avoid NaNs in the output explicitly
        result = np.nan_to_num(result, nan=0.0)

        # Normalize to N
        return N * result
    
    @staticmethod
    def double_sided_crystal_ball(x, mu, sigma, alpha_L, alpha_R, n_L, n_R, N):
        """
        Double-sided Crystal Ball function.

        Parameters:
        - x: Input data points.
        - mu: Mean of the Gaussian core.
        - sigma: Standard deviation of the Gaussian core.
        - alpha_L: Transition point for the left power-law tail.
        - n_L: Exponent of the left power-law tail.
        - alpha_R: Transition point for the right power-law tail.
        - n_R: Exponent of the right power-law tail.
        - N: Normalization constant.
        """
        x = np.asarray(x, dtype=float)
        if sigma <= 0 or alpha_L <= 0 or alpha_R <= 0 or n_L <= 0 or n_R <= 0:
            return np.full_like(x, np.inf)

        t = (x - mu) / sigma
        result = np.zeros_like(x, dtype=float)
        aL, aR = np.abs(alpha_L), np.abs(alpha_R)

        mask_g = (-aL <= t) & (t <= aR)
        result[mask_g] = np.exp(-0.5 * t[mask_g]**2)

        mask_l = t < -aL
        if np.any(mask_l):
            A_L = (n_L / aL)**n_L * np.exp(-0.5 * aL**2)
            B_L = n_L / aL - aL
            arg_l = B_L - t[mask_l]
            result[mask_l] = np.where(arg_l > 0, A_L * np.power(np.maximum(arg_l, 1e-12), -n_L), 0.0)

        mask_r = t > aR
        if np.any(mask_r):
            A_R = (n_R / aR)**n_R * np.exp(-0.5 * aR**2)
            B_R = n_R / aR - aR
            arg_r = B_R + t[mask_r]
            result[mask_r] = np.where(arg_r > 0, A_R * np.power(np.maximum(arg_r, 1e-12), -n_R), 0.0)

        return N * result
    

    #     x = np.array(x)
    #     t = (x - mu) / sigma
    #     result = np.zeros_like(x, dtype=float)

    #     # Define constants
    #     abs_alpha_L = np.abs(alpha_L)
    #     abs_alpha_R = np.abs(alpha_R)

    #     # Gaussian core
    #     mask_gaussian = (-alpha_L <= t) & (t <= alpha_R)
    #     result[mask_gaussian] = np.exp(-0.5 * t[mask_gaussian]**2)

    #     # Left power-law tail
    #     mask_left_tail = (t < -alpha_L)
    #     A_L = (n_L / alpha_L)**n_L * np.exp(-0.5 * alpha_L**2)
    #     B_L = n_L / alpha_L - alpha_L
    #     result[mask_left_tail] = A_L * (B_L - t[mask_left_tail])**(-n_L)

    #     # Right power-law tail
    #     mask_right_tail = (t > alpha_R)
    #     A_R = (n_R / alpha_R)**n_R * np.exp(-0.5 * alpha_R**2)
    #     B_R = n_R / alpha_R - alpha_R
    #     result[mask_right_tail] = A_R * (B_R + t[mask_right_tail])**(-n_R)

    #     return N * result

    @staticmethod
    def crystal_ball_mxb(x, alpha, n, mean, sigma, N, m, b):
        """
        Crystal Ball probability density function.

        Parameters:
        -----------
        x : array-like
            Input values where the function is evaluated.
        alpha : float
            Parameter defining the point where the Gaussian core transitions to the power-law tail.
            (alpha > 0 typically)
        n : float
            Parameter that defines the power of the tail.
        mean : float
            Mean (peak location) of the Gaussian core.
        sigma : float
            Standard deviation (width) of the Gaussian core.
        N : float
            Normalization factor (area under the curve).
        m : float, optional
            Slope of the background. The default is 0.
        b : float, optional
            Intercept of the background. The default is 0.

        Returns:
        --------
        array-like
            Function values evaluated at x.
        """
        return SpineSpectra.crystal_ball(x, alpha, n, mean, sigma, N) + m*x + b

    @staticmethod
    def gaussian(x, mean, sigma, N):
        """
        Gaussian probability density function.

        Parameters:
        -----------
        x : array_like
            Independent variable.
        mean : float
            Mean (peak location) of the Gaussian.
        sigma : float
            Standard deviation (width) of the Gaussian.
        N : float
            Normalization factor (area under the curve).

        Returns:
        --------
        array_like
            Gaussian function evaluated at x.
        """
        prefactor = N / (sigma * np.sqrt(2 * np.pi))
        exponent = -0.5 * ((x - mean) / sigma)**2
        return np.exp(exponent) * N / (sigma * np.sqrt(2 * np.pi))