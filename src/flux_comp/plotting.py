"""SED plots and fit diagnostics."""

import math
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from os.path import join

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

from .metrics import _values
from .results import FitSummary


def _matplotlib_array(values):
    """Copy numeric plotting values/masks without Astropy Column subclasses.

    Matplotlib's polygon stacking can produce malformed MaskedColumn objects.
    Values are already in the SED display units; this changes only the container.
    """
    return np.ma.array(np.asarray(values), mask=np.ma.getmaskarray(values),
                       copy=True, subok=False)


@dataclass
class _FitDiagnostics:
    wavelength: np.ndarray
    residual: np.ndarray
    sigma: np.ndarray
    valid: np.ndarray
    metric: str
    summary: FitSummary

    def draw(self, main, panel, highlight):
        wave = self.wavelength
        if highlight and len(wave) > 1:
            edges = np.r_[wave[0], (wave[1:] + wave[:-1]) / 2, wave[-1]]
            boundaries = np.flatnonzero(np.diff(np.r_[False, ~self.valid, False]))
            for start, stop in boundaries.reshape(-1, 2):
                for axis in (main, panel):
                    axis.axvspan(edges[start], edges[stop], color="#8998a8",
                                 alpha=0.19, lw=0, zorder=-2)
        usable = np.isfinite(self.sigma) & (self.sigma > 0)
        if usable.any():
            values = self.residual[usable] / self.sigma[usable]
            panel.axhspan(-1, 1, color="#dcefeb", lw=0, zorder=-1)
            panel.set_ylabel("Residual (σ)")
        else:
            usable = np.ones_like(self.residual, dtype=bool)
            values = self.residual
            panel.set_ylabel("Residual (fit units)")
        panel.axhline(0, color="#527084", lw=0.8)
        panel.scatter(wave[self.valid][usable], values, s=8, color="#116b73", linewidths=0)
        limit = max(abs(v) for v in panel.get_ylim())
        panel.set_ylim(-limit, limit)
        row = self.summary
        name = r"$\chi^2_\nu$" if self.metric == "reduced-chi2" else self.metric
        text = (f"{row.label}    ·    {name} = {row.statistic:.3g}    ·    "
                f"dof = {row.degrees_of_freedom}    ·    scale = {row.scale_factor:.4g}"
                f"    ·    offset = {row.offset:.3g}")
        panel.set_title(text, loc="left", fontsize=9, color="#345568", pad=8)


_PLOT_STYLE = {
    "font.family": "DejaVu Sans", "font.size": 10, "text.usetex": False,
    "mathtext.fontset": "dejavusans", "axes.formatter.use_mathtext": True,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "axes.edgecolor": "#a7b6c3", "axes.labelcolor": "#223e53",
    "xtick.color": "#41596c", "ytick.color": "#41596c",
    "legend.edgecolor": "#dae2e8", "legend.framealpha": 0.94,
}


class _PlottingMixin:
    @plt.rc_context(_PLOT_STYLE)
    def plot(self, spec_uncertainty=False, phot_uncertainty=False, show_grid=False, xscale="linear", yscale="linear", figure_size=None, margins=(0.02, 0.02), line_width=1.0, open_plot=True, plot_format="png",
             output_dir=tempfile.gettempdir(), offset=0, colors=None, label_bands=False, legend_below_plot=False, legend_beside_plot=False, legend_anchor=None, flat_legend=False, legend_no_border=False,
             spectral_features=None, feature_color="black", legend_location="best", reference_on_top=True, x_limits=None, y_limits=None, label_aside_curve=False, label_position="left", additional_legend_text=None,
             plot_spline=False, detect_gaps=True, *, show_residuals=False, highlight_masked=True):
        """
        Plots the spectral energy distribution (SED) of the waveflux data, with various customization options
        for visualizing fluxes, uncertainties, and annotations such as bands, spectral features, and legends.
        The plot can include multiple curves corresponding to different waveflux data, each with options for
        error bars, scaling, and various plot adjustments.

        Parameters:
        -----------
        spec_uncertainty : bool, optional, default=False
            If True, includes the spectral uncertainty (error bars) in the plot.

        phot_uncertainty : bool, optional, default=False
            If True, includes the photometric uncertainty (error bars) in the plot.

        show_grid : bool, optional, default=False
            If True, displays gridlines on the plot.

        xscale : str, optional, default="linear"
            The scale for the x-axis. Options are "linear" and "log".

        yscale : str, optional, default="linear"
            The scale for the y-axis. Options are "linear" and "log".

        figure_size : tuple of float, optional, default=None
            The size of the figure (width, height) in inches.

        margins : tuple of float, optional, default=(0.02, 0.02)
            The margins around the plot as a fraction of the axis range.

        line_width : float, optional, default=1.0
            The line width for the plotted curves.

        open_plot : bool, optional, default=True
            If True, the plot will be opened after being saved.

        plot_format : str, optional, default="png"
            The format of the saved plot file. Common options are "png", "jpg", or "pdf".

        output_dir : str, optional, default="tempfile.gettempdir()"
            Directory where the plot will be saved (default: system temp directory).

        offset : float, optional, default=0
            The vertical offset between the curves in the plot.

        colors : list of str or None, optional, default=None
            A list of specific colors to use for the curves.

        label_bands : bool, optional, default=False
            If True, labels the photometric bands used by the reference or template.

        legend_below_plot : bool, optional, default=False
            If True, the legend will be placed below the plot.

        legend_beside_plot : bool, optional, default=False
            If True, the legend will be placed beside the plot.

        legend_anchor : tuple of float, optional, default=None
            The anchor point for the legend's placement.

        flat_legend : bool, optional, default=False
            If True, places the legend items in a single row without wrapping.

        legend_no_border : bool, optional, default=False
            If True, removes the border from the legend.

        spectral_features : list of dict, optional, default=None
            A list of spectral feature dictionaries to annotate on the plot. Each dictionary should include:
            - "label": The label for the feature (str)
            - "type": The type of feature ("band" for range or "line" for single wavelength)
            - "wavelengths": List of wavelengths defining the feature (for "band" type, a range of wavelengths; for "line" type, individual wavelengths)
            - "offset": The vertical offset for the feature label.

        feature_color : str, optional, default="black"
            The color of the spectral feature annotations.

        legend_location : str, optional, default="best"
            The location of the legend on the plot. Options include "best", "upper right", "lower left", etc.

        reference_on_top : bool, optional, default=True
            If True, the reference curve is placed on top of other curves in the plot.

        x_limits : tuple of float, optional, default=None
            The x-axis limits as (xmin, xmax).

        y_limits : tuple of float, optional, default=None
            The y-axis limits as (ymin, ymax).

        label_aside_curve : bool, optional, default=False
            If True, labels the curves at the side of the plot (left or right).

        label_position : str, optional, default="left"
            The position of the curve labels when `label_aside_curve` is True. Options are "left", "right", or "both".

        additional_legend_text : tuple of (int, str), optional, default=None
            Adds additional text to the legend at the specified index.

        plot_spline: bool, optional, default=True
            If True, overplots the flux data points with a spline for visual guidance.

        detect_gaps : bool, optional, default=True
            Enable automatic detection of gaps in the spectrum based on wavelength differences.
            Gaps are identified where the difference between adjacent wavelengths exceeds a statistical threshold,
            and the plot will break the line at those points.

        show_residuals : bool
            Show the winning fit residuals in reference sigma units after compare().
            Without usable errors, show raw residuals in the original fitting units.
        highlight_masked : bool
            Shade samples excluded within the fit overlap on both panels.

        Returns:
        --------
        None

        Notes:
        ------
        - This method generates a plot for the spectral energy distribution (SED) from the waveflux data, optionally
          including uncertainties, labels, and spectral feature annotations.
        - The plot is saved to a file, and if `open_plot` is True, it is opened for viewing.
        - The plotting behavior can be customized with various optional parameters for axes scaling, figure size,
          color schemes, and more.
        - Spectral features can be annotated by providing a list of feature dictionaries. Each feature can be a band
          (range of wavelengths) or a line (individual wavelength).
        """
        number_of_waveflux = len(self.data)
        if show_residuals and self._diagnostics is None:
            raise ValueError("Run a successful SED.compare() before plotting residuals")
        if show_residuals:
            fig, (main, panel) = plt.subplots(
                2, 1, sharex=True, figsize=figure_size or (9, 6),
                gridspec_kw={"height_ratios": [3, 1], "hspace": 0.32})
            plt.sca(main)
        else:
            fig, main = plt.subplots(figsize=figure_size or (8, 4.6))
        if colors is None:
            palette = ["#174b75", "#d65b26", "#138579", "#835799", "#ba8430",
                       "#557eac", "#a53d63", "#677f43"]
            colors = [palette[i % len(palette)] for i in range(number_of_waveflux)]
        uncertainty_label = "±1σ"
        i = 0
        normalized = False
        for color, waveflux in zip(colors, self.data):
            is_reference = waveflux.reference
            normalized = waveflux.normalized
            label = waveflux.label
            data = waveflux.data.copy()
            if len(data) == 0:
                continue
            i += 1
            delta = offset * i
            zorder = 2 if (reference_on_top == is_reference) else 1
            data.sort("Wavelength")
            wavelength = data["Wavelength"]
            flux = data["Flux"]
            uncertainty = data["Uncertainty"]
            if is_reference or number_of_waveflux == 1:
                ref_wavelength = wavelength
                ref_flux = flux
            if waveflux.photometry:
                used_bands = waveflux.used_bands
                if is_reference and label_bands and used_bands:
                    if flat_legend:
                        label = label + ": " if len(label) > 0 else ""
                        label += ", ".join(used_bands)
                    else:
                        label = label + ":\n" if len(label) > 0 else ""
                        for i, used_band in enumerate(used_bands):
                            sep = ",\n" if i % 3 == 0 else ", "
                            sep = "" if i == 0 else sep
                            label += sep + used_band

                if plot_spline:
                    width = 0
                else:
                    width = line_width if waveflux.connect_markers else 0

                from matplotlib.colors import to_rgba
                if phot_uncertainty:
                    plt.errorbar(wavelength, flux + delta, marker='o', ms=3, lw=width, color=to_rgba(color, alpha=0.4),
                                 markeredgewidth=0.8, markeredgecolor=color, markerfacecolor="white", label=label, zorder=zorder,
                                 elinewidth=0.8, capsize=0, yerr=uncertainty)
                else:
                    plt.errorbar(wavelength, flux + delta, marker='o', ms=3, lw=width, color=to_rgba(color, alpha=0.4),
                                 markeredgewidth=0.8, markeredgecolor=color, markerfacecolor="white", label=label, zorder=zorder)

                if plot_spline and waveflux.connect_markers:
                    interp = PchipInterpolator(wavelength, flux)
                    wl_dense = np.linspace(wavelength.min(), wavelength.max(), 1000)
                    flux_dense = interp(wl_dense)
                    plt.plot(wl_dense, flux_dense + delta, lw=line_width, color=color, alpha=0.5, zorder=0)
            else:
                if detect_gaps and len(wavelength) > 2:
                    spacing = np.diff(_values(wavelength))
                    threshold = np.nanmean(spacing) + 2 * np.nanstd(spacing)
                    gaps = np.flatnonzero(spacing > threshold) + 1
                    if gaps.size:
                        # Break the curve without discarding either endpoint.
                        flux = np.insert(_values(flux), gaps, np.nan)
                        uncertainty = np.insert(_values(uncertainty), gaps, np.nan)
                        wavelength = np.insert(_values(wavelength), gaps, np.nan)

                if (plot_spline and len(wavelength) > 1 and np.all(np.diff(wavelength) > 0)
                        and np.isfinite(_values(flux)).all()
                        and (not spec_uncertainty or np.isfinite(_values(uncertainty)).all())):
                    interp = PchipInterpolator(wavelength, flux)
                    if spec_uncertainty:
                        interp_unc = PchipInterpolator(wavelength, uncertainty)
                    wavelength = np.linspace(wavelength.min(), wavelength.max(), 1000)
                    flux = interp(wavelength)
                    if spec_uncertainty:
                        uncertainty = interp_unc(wavelength)

                plt.plot(wavelength, flux + delta, lw=line_width, color=color, label=label, zorder=zorder)
                if spec_uncertainty:
                    flux_lower_bound = flux - uncertainty
                    flux_upper_bound = flux + uncertainty
                    plt.fill_between(_matplotlib_array(wavelength),
                                     _matplotlib_array(flux_lower_bound + delta),
                                     _matplotlib_array(flux_upper_bound + delta),
                                     color=color, alpha=0.16, lw=0, label=uncertainty_label)
                    uncertainty_label = "_nolegend_"
            if label_aside_curve:
                if label_position == "left" or label_position == "both":
                    plt.text(wavelength[0], (flux + delta)[0], waveflux.label, fontsize=7, color=color, ha="right", va="bottom")
                if label_position == "right" or label_position == "both":
                    plt.text(wavelength[-1], (flux + delta)[-1], waveflux.label, fontsize=7, color=color, ha="left", va="bottom")

        plt.xscale(xscale)
        plt.yscale(yscale)

        if show_grid:
            main.grid(color="#dce5eb", linewidth=0.6)
            if show_residuals:
                panel.grid(color="#dce5eb", linewidth=0.6)

        plt.margins(x=margins[0], y=margins[1])

        xlabel_axis = panel if show_residuals else main
        xlabel_axis.set_xlabel("Wavelength (µm)", labelpad=7)
        if normalized:
            plt.ylabel("Normalized Flux")
        else:
            plt.ylabel(f"Flux [{self.flux_unit:latex_inline}]")

        if x_limits:
            xmin, xmax = x_limits
            if xmin:
                plt.xlim(left=xmin)
            if xmax:
                plt.xlim(right=xmax)

        if y_limits:
            ymin, ymax = y_limits
            if ymin:
                plt.ylim(bottom=ymin)
            if ymax:
                plt.ylim(top=ymax)

        legend_fontsize = 9

        if not label_aside_curve:
            if additional_legend_text:
                handles, labels = plt.gca().get_legend_handles_labels()
                index = additional_legend_text[0]
                labels.insert(index, additional_legend_text[1])
                handles.insert(index, plt.Line2D([0], [0], color="None"))
            else:
                handles, labels = None, None
            if legend_below_plot:
                anchor = legend_anchor if legend_anchor else (0.5, -0.95 if show_residuals else -0.24)
                if handles and labels:
                    legend = plt.legend(handles, labels, bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                else:
                    legend = plt.legend(bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                legend.get_frame().set_facecolor("none")
                legend.get_frame().set_linewidth(0)
            elif legend_beside_plot:
                anchor = legend_anchor if legend_anchor else (1.1, 0.5)
                if handles and labels:
                    legend = plt.legend(handles, labels, bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                else:
                    legend = plt.legend(bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                legend.get_frame().set_facecolor("none")
                legend.get_frame().set_linewidth(0)
            else:
                if handles and labels:
                    legend = plt.legend(handles, labels, loc=legend_location, fontsize=legend_fontsize)
                else:
                    legend = plt.legend(loc=legend_location, fontsize=legend_fontsize)
                if legend_no_border:
                    legend.get_frame().set_facecolor("none")
                    legend.get_frame().set_linewidth(0)
                else:
                    legend.get_frame().set_facecolor("white")
                    legend.get_frame().set_boxstyle("Square")
                    legend.get_frame().set_linewidth(0.5)

        if self.target_name:
            main.set_title(self.target_name, fontsize=14, fontweight="bold", color="#16364e", pad=15)

        # Plot spectral features
        if spectral_features:
            # Check if feature range overlaps spectrum wavelength range
            features_matching_range = []
            min_wave, max_wave = np.nanmin(ref_wavelength), np.nanmax(ref_wavelength)
            for feature in spectral_features:
                min_wave_feature, max_wave_feature = (feature["wavelengths"][0], feature["wavelengths"][-1])
                if min_wave_feature > max_wave or max_wave_feature < min_wave:
                    continue
                if min_wave_feature < min_wave and max_wave_feature > min_wave:
                    if feature["type"] == "band":
                        feature["wavelengths"][0] = min_wave
                    else:
                        feature["wavelengths"] = [w for w in feature["wavelengths"] if w >= min_wave]
                if max_wave_feature > max_wave and min_wave_feature < max_wave:
                    if feature["type"] == "band":
                        feature["wavelengths"][-1] = max_wave
                    else:
                        feature["wavelengths"] = [w for w in feature["wavelengths"] if w <= max_wave]
                features_matching_range.append(feature)

            # Find the highest flux value within each feature's wavelength range
            feature_flux_values = []
            for feature in features_matching_range:
                min_wave_feature, max_wave_feature = (feature["wavelengths"][0], feature["wavelengths"][-1])
                indices = np.nonzero((ref_wavelength >= min_wave_feature) & (ref_wavelength <= max_wave_feature))
                if len(indices[0]) == 0:
                    indices = self.find_nearest(ref_wavelength, (min_wave_feature + max_wave_feature) / 2)
                max_flux_value = np.nanmax(ref_flux[indices])
                feature_flux_values.append(max_flux_value)

            mean_flux = np.nanmean(ref_flux)
            exp = self.get_exponent(mean_flux)
            flux_offset = 10 ** exp
            for index, item in enumerate(feature_flux_values[1:], 1):
                prev_item = feature_flux_values[index - 1]
                delta = abs(prev_item - item)
                if delta < flux_offset / 2:
                    feature_flux_values[index] = item + flux_offset

            # Plot lines for spectral features at the highest flux values
            y_offset = 10 ** exp
            for i, feature in enumerate(features_matching_range):
                feature_label, feature_type, wavelengths = (feature["label"], feature["type"], feature["wavelengths"])
                offset = feature["offset"] if "offset" in feature else 1
                max_flux_value = feature_flux_values[i]
                if feature_type == "band":
                    min_wave, max_wave = (feature["wavelengths"][0], feature["wavelengths"][-1])
                    y = max_flux_value + y_offset * offset
                    plt.hlines(xmin=min_wave, xmax=max_wave, y=y, lw=0.5, color=feature_color, linestyle="-")
                    plt.text((min_wave + max_wave) / 2, y, f"{feature_label}", fontsize=7, color=feature_color, ha="center", va="bottom")
                else:
                    for wavelength in wavelengths:
                        line_offset = y_offset / 5
                        line_length = y_offset / 2
                        ymin = max_flux_value + line_offset * offset
                        plt.vlines(x=wavelength, ymin=ymin, ymax=ymin + line_length, lw=0.5, color=feature_color, linestyle="-")
                    plt.text(np.nanmean(wavelengths), ymin + line_length, f"{feature_label}", fontsize=7, color=feature_color, ha="center", va="bottom")

        if show_residuals:
            self._diagnostics.draw(main, panel, highlight_masked)

        # Save and open the plot
        target_name = self.target_name if self.target_name else "SED"
        target_name = target_name.replace(" ", "_")
        filename = join(output_dir, target_name + "." + plot_format)
        plt.savefig(filename, dpi=300, bbox_inches="tight", format=plot_format)
        plt.close(fig)

        # Show plot
        if open_plot:
            self.start_file(filename)

    def find_nearest(self, array, value):
        array = np.asarray(array)
        return (np.abs(array - value)).argmin()

    def get_exponent(self, number):
        base10 = math.log10(abs(number))
        return math.floor(base10)

    def start_file(self, filename):
        if sys.platform == "win32":
            os.startfile(filename)
        else:
            opener = "open" if sys.platform == "darwin" else "evince"
            subprocess.call([opener, filename])
