import importlib.util
import os
import sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# the panel letters of the manuscript figures (figures_ibis; loaded by path since all the scripts' modules are named common.py)
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_spec = importlib.util.spec_from_file_location("figures_common", f"{REPO}/figures_ibis/scripts/common.py")
sys.modules["figures_common"] = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sys.modules["figures_common"])
from figures_common import add_panel_letters  # noqa: E402

# the tuning grid's error rates (results.csv, from 02_tune_ibis.sh), plotted in two figures of three rows (one parameter on the x axis per row)
# by three panels (one error measure per panel)
df = pd.read_csv("results.csv")
y_vars = ["NEG_MEAN_ERR", "NEG_MAX_ERR", "POS_MEAN_ERR"]
y_labels = ["Negative Control Mean Error", "Negative Control Maximum Error", "Positive Control Mean Error"]


def plot_row(axes, data, x, hue, style, xlabel, note=None):
    """One row of three panels: each error measure against one parameter (x), one line per value of the other two (hue, style), with a
    legend for each of them to the right of the row, outside the panels (placed by stack_legends once the layout is final); note: a line of
    text under the row. Returns the two legends."""
    for i, (ax, y_var, y_label) in enumerate(zip(axes, y_vars, y_labels)):
        sns.lineplot(data=data, x=x, y=y_var, hue=hue, style=style, dashes=False, markers=True, palette="viridis", ax=ax, legend=(i==0))
        ax.set_xlabel(xlabel)
        ax.set_ylabel(y_label)

    # seaborn's single legend lists the hue title, its values, then the style title and its values: split it into one legend for each
    handles, labels = axes[0].get_legend_handles_labels()
    axes[0].get_legend().remove()
    k = labels.index(style)
    legends = []
    for title, group in [(hue, slice(1, k)), (style, slice(k + 1, None))]:
        leg = axes[-1].legend(handles[group], labels[group], title=title, alignment="left", loc="upper left", bbox_to_anchor=(1.02, 1),
                              frameon=False)
        axes[-1].add_artist(leg)  # (kept when the next legend is made)
        leg.set_clip_on(False)  # add_artist clips it to the panel
        legends.append(leg)

    if note:
        # just under the middle panel's x axis label, left out of the layout (the rows are spaced to fit it)
        text = axes[1].annotate(note, xy=(0.5, 0), xycoords=axes[1].xaxis.label, xytext=(0, -6), textcoords="offset points", ha="center", va="top",
                                fontsize=11)
        text.set_in_layout(False)
    return legends


def stack_legends(ax, legends, gap=6):
    """The legends one under the other right of ax (the same horizontal position in every row), gap points apart, centered on the row."""
    fig = ax.figure
    fig.canvas.draw()
    height = ax.get_window_extent().height
    heights = [leg.get_window_extent().height / height for leg in legends]  # in axes fractions
    gap = gap * fig.dpi / 72 / height
    top = 0.5 + (sum(heights) + gap * (len(legends) - 1)) / 2
    for leg, h in zip(legends, heights):
        leg.set_bbox_to_anchor((1.02, top), transform=ax.transAxes)
        top -= h + gap


def length_row(axes):
    """Minimum segment length."""
    return plot_row(axes, df, "LENGTH", "MARKERS", "ERROR", "Minimum Segment Length")


def markers_row(axes):
    """Minimum number of markers."""
    return plot_row(axes, df, "MARKERS", "LENGTH", "ERROR", "Minimum Number of Markers")


def subset_markers_row(axes):
    """Minimum number of markers, for a minimum segment length of 0.5 cM (one color and marker per error rate; lines that overlap, e.g. 0.008
    and 0.01, have identical results)."""
    subset = df[(df["LENGTH"]==0.5)].astype({"ERROR": str})
    return plot_row(axes, subset, "MARKERS", "ERROR", "LENGTH", "Minimum Number of Markers",
                    note="error rates 0.008 and 0.01 (and 0.02 and 0.04) give (nearly) identical results, so their lines overlap")


def error_row(axes):
    """Acceptable error rate."""
    return plot_row(axes, df, "ERROR", "LENGTH", "MARKERS", "Acceptable Error Rate")


def subset_error_row(axes):
    """Acceptable error rate, for a minimum segment length of 0.5 cM and 100 or 200 minimum markers (one color and marker per minimum number
    of markers)."""
    subset = df[(df["LENGTH"]==0.5) & ((df["MARKERS"]==100) | (df["MARKERS"]==200))].astype({"MARKERS": str})
    return plot_row(axes, subset, "ERROR", "MARKERS", "LENGTH", "Acceptable Error Rate")


# (1) the whole grid: segment length (A-C), number of markers (D-F) and error rate (G-I); (2) the same with the number of markers and error
# rate rows for the chosen segment length only
for path, rows in [("tuning_plots/parameter_tuning.png", [length_row, markers_row, error_row]),
                   ("tuning_plots/parameter_tuning_subset.png", [length_row, subset_markers_row, subset_error_row])]:
    fig, axes = plt.subplots(3, 3, figsize=(18, 15))
    legends = [row(row_axes) for row, row_axes in zip(rows, axes)]
    plt.tight_layout(h_pad=6)  # room between the rows for the panel letters (and the note)
    for row_axes, row_legends in zip(axes, legends):
        stack_legends(row_axes[-1], row_legends)
    add_panel_letters(fig, axes.flatten(), fontsize=22, anchor="label")
    plt.savefig(path, dpi=450, bbox_inches="tight", pad_inches=0.05)
    plt.close()