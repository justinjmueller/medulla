import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import confusion_matrix

from artists import SpineArtist
from style import Style
from variable import Variable
from utilities import mark_pot, mark_preliminary

class ConfusionMatrix(SpineArtist):
    """
    A class to create a confusion matrix given a pair of variables that
    represent predicted and true class labels. The confusion matrix
    provides a summary of the prediction results on a classification
    problem. It shows the number of correct and incorrect predictions
    with respect to the true class labels, and how they are distributed
    amongst the available classes.

    Attributes
    ----------
    _title : str
        The title of the artist. This will be placed at the top of the
        axis assigned to the artist.
    _categories : dict
        A dictionary mapping the category key to the category name.
    _true_labels : Variable
        The Variable that contains the true class labels.
    _predicted_labels : Variable
        The Variable that contains the predicted class labels.
    _xlabel : str
        The x-axis label for the confusion matrix.
    _ylabel : str
        The y-axis label for the confusion matrix.
    """
    def __init__(self, categories, true_labels, predicted_labels, **kwargs):
        """
        Parameters
        ----------
        categories : dict
            A dictionary mapping the category key to the category name.
        true_labels : Variable
            The Variable that contains the true class labels.
        predicted_labels : Variable
            The Variable that contains the predicted class labels.
        kwargs : dict, optional
            title : str, optional
                The title of the confusion matrix. If not provided, a
                default title will be used.
            xlabel : str, optional
                The x-axis label for the confusion matrix. If not
                provided, a default label will be used.
            ylabel : str, optional
                The y-axis label for the confusion matrix. If not
                provided, a default label will be used.
        """
        # Keyword arguments
        title = kwargs.get('title', None)
        self._xlabel = kwargs.get('xlabel', 'Class Prediction')
        self._ylabel = kwargs.get('ylabel', 'Class Label')

        super().__init__(title=title)
        self._categories = categories
        self._true_labels = true_labels
        self._predicted_labels = predicted_labels

        # Modify categories to include a placeholder for NaN values
        self._categories[-1] = 'Null'

        # Initialize the confusion matrix with zeros.
        self._confusion_matrix = np.zeros((len(categories), len(categories)), dtype=int)

    def add_sample(self, sample, is_ordinate):
        """
        Add a sample to the confusion matrix.

        Parameters
        ----------
        sample : Sample
            The sample containing the predicted and true class labels.
        is_ordinate : bool
            Indicates whether the sample is an ordinate (true label) or not.
        """
        super().add_sample(sample, is_ordinate)

        # Update the confusion matrix with the sample's true and
        # predicted labels.
        data, _ = sample.get_data([self._true_labels._key, self._predicted_labels._key])
        for category, values in data.items():
            if category not in self._categories.keys():
                continue
            true_labels = values[0]
            predicted_labels = values[1]

            # The predicted label may contain NaN values, which should
            # be replaced with a placeholder for the confusion matrix.
            predicted_labels = np.nan_to_num(predicted_labels, nan=-1)

            # Update the confusion matrix with the true and predicted
            # labels for the current sample.
            self._confusion_matrix += confusion_matrix(true_labels, predicted_labels, labels=list(self._categories.keys()))


    def draw(self, ax, style, **kwargs):
        """
        Draw the confusion matrix on the provided axis.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axis on which to draw the confusion matrix.
        style : Style
            The style to use for drawing the confusion matrix.
        **kwargs : dict
            show_null_column : bool, optional
                If True, the null row (for NaN predicted values) will be shown.
                Default is False.
            show_counts : bool, optional
                If True, display raw particle counts below the percentages.
                Default is True.
            pct_fmt : str, optional
                Format specifier for cell percentages (e.g. '.2%', '.1%').
                Default is '.2%'.
            count_fmt : str, optional
                Format string for cell particle counts (e.g. '({:,})', '{:,}').
                Default is '({:,})'.
            hide_zeros : bool, optional
                If True, omit text annotations on cells with zero counts.
                Default is False.
            normalize : str, optional
                Normalization mode: 'true' (columns sum to 100%, recall/efficiency),
                'pred' (rows sum to 100%, purity), or 'all' (total sums to 100%).
                Default is 'true'.
            cmap : str or Colormap, optional
                Matplotlib colormap name (e.g. 'Blues', 'cividis', 'YlGnBu').
                Defaults to the active style sheet's image.cmap.
            vmin : float, optional
                Minimum colormap value. Default is 0.0.
            vmax : float, optional
                Maximum colormap value. Default is 1.0.
            show_colorbar : bool, optional
                If True, attach a colorbar alongside the matrix. Default is False.
            colorbar_label : str, optional
                Label for the colorbar when show_colorbar is True.
                Default is 'Fraction of True Species'.
            cell_borders : bool, optional
                If True, draw subtle gridlines separating matrix cells.
                Default is True.
            border_color : str, optional
                Color of cell border gridlines. Default is 'white'.
            border_linewidth : float, optional
                Line width of cell border gridlines. Default is 0.8.
            pct_fontsize : float, optional
                Font size for percentage annotations. Default is 11.
            pct_fontweight : str, optional
                Font weight for percentage annotations. Default is 'bold'.
            count_fontsize : float, optional
                Font size for count annotations. Default is 8.5.
            count_fontweight : str, optional
                Font weight for count annotations. Default is 'normal'.
            count_alpha : float, optional
                Alpha opacity for count annotations. Default is 0.9.
            text_light_color : str, optional
                Text color used on dark cells. Default is 'white'.
            text_dark_color : str, optional
                Text color used on bright cells. Default is 'black'.
            text_color_threshold : float, optional
                Perceptual luminance threshold in [0, 1] separating dark and
                bright cells. Default is 0.45.
            xlabel_fontsize : float, optional
                Font size for the x-axis label. Default is 15.
            ylabel_fontsize : float, optional
                Font size for the y-axis label. Default is 15.
            tick_fontsize : float, optional
                Font size for the x/y tick labels. Default is 13.
            ytick_rotation : float, optional
                Rotation angle in degrees for y-axis tick labels. Default is 0.
            header_fontsize : float, optional
                Font size for the preliminary and POT header text. Default is 13.
            header_vadj : float, optional
                Vertical adjustment for header text. Default is 0.01.
        """
        show_null_column = kwargs.get('show_null_column', False)
        show_counts = kwargs.get('show_counts', True)
        pct_fmt = kwargs.get('pct_fmt', '.2%')
        count_fmt = kwargs.get('count_fmt', '({:,})')
        hide_zeros = kwargs.get('hide_zeros', False)
        normalize = kwargs.get('normalize', 'true')
        cmap = kwargs.get('cmap', None)
        vmin = kwargs.get('vmin', 0.0)
        vmax = kwargs.get('vmax', 1.0)
        show_colorbar = kwargs.get('show_colorbar', False)
        colorbar_label = kwargs.get('colorbar_label', 'Fraction of True Species')
        cell_borders = kwargs.get('cell_borders', True)
        border_color = kwargs.get('border_color', 'white')
        border_linewidth = kwargs.get('border_linewidth', 0.8)
        pct_fontsize = kwargs.get('pct_fontsize', 11)
        pct_fontweight = kwargs.get('pct_fontweight', 'bold')
        count_fontsize = kwargs.get('count_fontsize', 8.5)
        count_fontweight = kwargs.get('count_fontweight', 'normal')
        count_alpha = kwargs.get('count_alpha', 0.9)
        text_light_color = kwargs.get('text_light_color', 'white')
        text_dark_color = kwargs.get('text_dark_color', 'black')
        text_color_threshold = kwargs.get('text_color_threshold', 0.45)
        xlabel_fontsize = kwargs.get('xlabel_fontsize', 15)
        ylabel_fontsize = kwargs.get('ylabel_fontsize', 15)
        tick_fontsize = kwargs.get('tick_fontsize', 13)
        ytick_rotation = kwargs.get('ytick_rotation', 0)
        header_fontsize = kwargs.get('header_fontsize', 13)
        header_vadj = kwargs.get('header_vadj', 0.01)

        super().draw(ax, style)

        # Keep both raw integer counts and normalized fractions aligned.
        counts = self._confusion_matrix.astype(int)

        # Find the index of the NaN category (label -1)
        labels = list(self._categories.keys())
        nan_index = labels.index(-1)

        # Remove the row for true label -1 (NaN), optionally keep predicted -1 column
        counts = np.delete(counts, nan_index, axis=0)
        if not show_null_column:
            counts = np.delete(counts, nan_index, axis=1)
            labels.pop(nan_index)

        # Normalize according to requested mode
        cm = counts.astype(float)
        if normalize == 'true':
            denom = cm.sum(axis=1, keepdims=True)
            cm = np.divide(cm, denom, out=np.zeros_like(cm), where=denom != 0)
        elif normalize == 'pred':
            denom = cm.sum(axis=0, keepdims=True)
            cm = np.divide(cm, denom, out=np.zeros_like(cm), where=denom != 0)
        elif normalize == 'all':
            total = cm.sum()
            cm = cm / total if total != 0 else np.zeros_like(cm)

        # Build index (true) and column (predicted) labels
        row_labels = [self._categories[lbl] for lbl in labels if lbl != -1]
        col_labels = [self._categories[lbl] for lbl in labels]

        # Transpose so x-axis = true species, y-axis = predicted species, and reverse y-axis
        cm_df = pd.DataFrame(cm, index=row_labels, columns=col_labels).T.iloc[::-1]
        counts_df = pd.DataFrame(counts, index=row_labels, columns=col_labels).T.iloc[::-1]

        # Plot the confusion matrix using a heatmap.
        im = ax.imshow(cm_df, interpolation='nearest', cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_title(self._title)
        ax.set_xlabel(self._xlabel, fontsize=xlabel_fontsize)
        ax.set_ylabel(self._ylabel, fontsize=ylabel_fontsize)

        if show_colorbar:
            cbar = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.set_label(colorbar_label, fontsize=tick_fontsize)
            cbar.ax.tick_params(labelsize=tick_fontsize - 1)

        # Add annotations with automatic luminance-based contrast for any colormap.
        nrows, ncols = cm_df.shape
        for i in range(nrows):
            for j in range(ncols):
                val = cm_df.iloc[i, j]
                cnt = int(counts_df.iloc[i, j])
                if hide_zeros and cnt == 0:
                    continue

                r, g, b, _ = im.cmap(im.norm(val))
                luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
                color = text_dark_color if luminance >= text_color_threshold else text_light_color

                if show_counts:
                    ax.text(
                        j, i - 0.11, format(val, pct_fmt),
                        ha='center', va='center', color=color,
                        fontsize=pct_fontsize, fontweight=pct_fontweight,
                    )
                    ax.text(
                        j, i + 0.16, count_fmt.format(cnt),
                        ha='center', va='center', color=color,
                        fontsize=count_fontsize, fontweight=count_fontweight,
                        alpha=count_alpha,
                    )
                else:
                    ax.text(
                        j, i, format(val, pct_fmt),
                        ha='center', va='center', color=color,
                        fontsize=pct_fontsize, fontweight=pct_fontweight,
                    )

        # Set the ticks and labels.
        ax.set_xticks(np.arange(ncols))
        ax.set_yticks(np.arange(nrows))
        ax.set_xticklabels(cm_df.columns, fontsize=tick_fontsize)
        ax.set_yticklabels(cm_df.index, rotation=ytick_rotation, va='center', fontsize=tick_fontsize)
        ax.tick_params(axis='both', which='major', length=5, top=False, right=False)

        if cell_borders:
            ax.set_xticks(np.arange(-0.5, ncols, 1), minor=True)
            ax.set_yticks(np.arange(-0.5, nrows, 1), minor=True)
            ax.grid(which='minor', color=border_color, linestyle='-', linewidth=border_linewidth)
            ax.tick_params(axis='both', which='minor', length=0)
        else:
            ax.tick_params(axis='both', which='minor', bottom=False, left=False, top=False, right=False)

        if style.mark_pot:
            mark_pot(ax, self._exposure, style.mark_pot_horizontal, vadj=header_vadj, fontsize=header_fontsize)
        if style.mark_preliminary is not None:
            mark_preliminary(ax, style.mark_preliminary, vadj=header_vadj, fontsize=header_fontsize)