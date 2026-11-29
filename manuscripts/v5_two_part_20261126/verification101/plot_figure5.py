"""Plot the frozen Figure 5 curves and the endpoint-region sensitivity band."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator

NATIVE_MEDIAN = 29.27456283569336
TEAL = "#165e5f"
PRIMARY_TEAL = "#86b4b0"
SENSITIVITY_TEAL = "#e2edeb"
VIOLET = "#76447d"
PRIMARY_VIOLET = "#e3d8e8"
ALTERNATIVE = "#504e50"


def ribbon(ax, frame, lower, upper, color, zorder):
    ax.fill_between(frame.value.to_numpy(), frame[lower].to_numpy(),
                    frame[upper].to_numpy(), facecolor=color, linewidth=0,
                    zorder=zorder)


def configure_axis(ax, letter, title, subtitle):
    ax.set_yscale("log")
    ax.set_xlim(8, 57.1)
    ax.set_ylim(.205, 3.17)
    ticks = [.25, .5, 1, 2, 3]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FixedFormatter(["0.25", "0.5", "1", "2", "3"]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks([10, 20, 30, 40, 50])
    ax.tick_params(length=3, color="#475859", pad=4)
    for name in ["left", "bottom"]:
        ax.spines[name].set_color("#556666")
        ax.spines[name].set_linewidth(.65)
    ax.axhline(1, color="#657170", linewidth=.8, linestyle=(0,(2,3)), zorder=3)
    ax.text(0, 1.20, letter, transform=ax.transAxes, fontweight="bold", fontsize=11)
    ax.text(.09, 1.20, title, transform=ax.transAxes, fontweight="bold", fontsize=10.5)
    ax.text(.09, 1.075, subtitle, transform=ax.transAxes, fontsize=8.1, color="#3b4c4c")


def render(jackknife, novelty, out):
    a = pd.read_csv(jackknife).query("species == 'Cirsium vulgare'").sort_values("value")
    data = pd.read_csv(novelty).query("species == 'Cirsium vulgare' and trait == 'chroma'")
    b = data.query("definition == 'native_core95'").sort_values("value")
    alternative = data.query("definition == 'density_surplus'").sort_values("value")
    assert len(a) == len(b) == len(alternative) == 101
    np.testing.assert_allclose(a.value, b.value, rtol=0, atol=1e-10)
    assert (a.jackknife_lower <= a.original_lower).all()
    assert (a.jackknife_upper >= a.original_upper).all()

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.1,
                         "axes.labelsize": 8.2, "pdf.fonttype": 42,
                         "svg.fonttype": "none", "axes.spines.right": False,
                         "axes.spines.top": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.84), sharex=True, sharey=True)
    fig.subplots_adjust(left=.10, right=.98, top=.81, bottom=.31, wspace=.16)
    configure_axis(left, "a", "Introduced / native", "338 climate-matched pairs")
    configure_axis(right, "b", "Novel / analogous", "146 pairs within introduced regions")

    ribbon(left, a, "jackknife_lower", "jackknife_upper", SENSITIVITY_TEAL, 1)
    ribbon(left, a, "original_lower", "original_upper", PRIMARY_TEAL, 2)
    left.plot(a.value, a.ratio, color=TEAL, linewidth=2.0, zorder=4)
    left.plot(NATIVE_MEDIAN, 1, "o", color=TEAL, markersize=3, zorder=5)

    ribbon(right, b, "lo", "hi", PRIMARY_VIOLET, 1)
    right.plot(b.value, b.relative_enrichment, color=VIOLET, linewidth=2.0, zorder=4)
    right.plot(alternative.value, alternative.relative_enrichment, color=ALTERNATIVE,
               linestyle=(0, (4,3)), linewidth=1.25, zorder=4)
    right.plot(NATIVE_MEDIAN, 1, "o", color=VIOLET, markersize=3, zorder=5)
    left.set_ylabel("Conditional relative density ratio")
    fig.text(.54, .19, "Photographed capitulum chroma (CIELAB C*)", ha="center", fontsize=9)

    handles_a = [Patch(facecolor=PRIMARY_TEAL, label="Original pointwise 95% interval"),
                 Patch(facecolor=SENSITIVITY_TEAL, edgecolor="#adbfbb", linewidth=.6,
                       label="Region-deletion 95% interval")]
    handles_b = [Patch(facecolor=PRIMARY_VIOLET, label="Native 95% core: pointwise 95% interval"),
                 Line2D([], [], color=ALTERNATIVE, linestyle=(0,(4,3)), linewidth=1.25,
                        label="Density-surplus definition (316 pairs)")]
    for x, handles in [(.107, handles_a), (.58, handles_b)]:
        fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(x, .033),
                   frameon=False, fontsize=7.3, borderaxespad=0, labelspacing=.55,
                   handlelength=1.65)
    fig.savefig(out.with_suffix(".pdf"), metadata={"Title":"Conditional chroma enrichment in Cirsium vulgare"})
    fig.savefig(out.with_suffix(".svg"))
    fig.savefig(out.with_suffix(".png"), dpi=450)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("jackknife")
    parser.add_argument("novel")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    render(args.jackknife, args.novel, args.out)
