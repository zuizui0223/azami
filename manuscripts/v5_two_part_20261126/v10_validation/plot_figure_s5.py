"""Render supplementary Figure S5 from its two identifier-free source tables."""
from argparse import ArgumentParser
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator

INK = "#253b42"
RULE = "#50656b"
ASSESSABLE = "#475e6b"
UNASSESSABLE = "#d5dde0"
PANEL_COLOR = {"5a": "#1d6565", "5b": "#754780"}
MODELS = ["all_original", "retained_original", "retained_reaggregated"]


def draw_counts(ax, counts):
    order = [("5a", "native"), ("5a", "introduced"), ("5b", "analogous"), ("5b", "novel")]
    data = counts.set_index(["panel", "group"]).loc[order]
    assert (data.assessable_heads + data.unassessable_heads).equals(data.contributing_heads)
    assert data.sampled_observations.eq(3).all() and data.sampled_chroma_strata.eq(3).all()
    ys = np.array([3.3, 2.4, 1.1, .2])
    ax.barh(ys, data.assessable_heads, height=.61, color=ASSESSABLE, zorder=3)
    ax.barh(ys, data.unassessable_heads, left=data.assessable_heads,
            height=.61, color=UNASSESSABLE, zorder=3)
    for y, row in zip(ys, data.itertuples()):
        ax.text(row.assessable_heads/2, y, str(row.assessable_heads),
                ha="center", va="center", color="white", fontsize=8, weight="bold")
        ax.text(row.assessable_heads + row.unassessable_heads/2, y, str(row.unassessable_heads),
                ha="center", va="center", color=INK, fontsize=8)
    ax.set_yticks(ys, ["Native (5a)", "Introduced (5a)", "Analogous (5b)", "Novel (5b)"])
    ax.tick_params(axis="y", length=0, pad=5)
    ax.set(xlim=(0, 22.2), ylim=(-.4, 3.95), xlabel="Number of contributing heads")
    ax.xaxis.set_major_locator(FixedLocator([0, 5, 10, 15, 20]))
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color="#e6e9e9", linewidth=.55)
    ax.legend(handles=[Patch(color=ASSESSABLE, label="Assessable"),
                       Patch(color=UNASSESSABLE, label="Unassessable")],
              loc="lower left", bbox_to_anchor=(-.025, 1.04), ncol=2,
              handlelength=1.0, handleheight=.7, columnspacing=1.2,
              fontsize=7.6, borderaxespad=0, frameon=False)


def draw_curvature(ax, data):
    ticks = np.arange(len(MODELS))
    ax.axhline(0, color=RULE, linestyle=(0, (3, 3)), linewidth=.8)
    for panel, marker, label, position in [("5a", "o", "5a   Introduced / native", 8),
                                          ("5b", "s", "5b   Novel / analogous", -9)]:
        model = data[data.figure5_panel.eq(panel)].set_index("model").loc[MODELS]
        estimates = model.quadratic_coefficient.to_numpy()
        c = PANEL_COLOR[panel]
        ax.plot(ticks, estimates, color=c, linewidth=1.35, marker=marker,
                markersize=4.7, markerfacecolor=c, label=label, zorder=3)
        for x, estimate in zip(ticks, estimates):
            number = f"{estimate:.3f}".replace("-", "−")
            ax.annotate(number, (x, estimate), xytext=(0, position),
                        textcoords="offset points", ha="center", color=c, fontsize=7.8,
                        va="bottom" if position>0 else "top")
    ax.set_xticks(ticks, ["Full sample\nOriginal C*", "Retained\nOriginal C*", "Retained\nRecomputed C*"])
    ax.set(xlim=(-.31, 2.32), ylim=(-.255, .262), ylabel="Quadratic C* coefficient")
    ax.yaxis.set_major_locator(FixedLocator([-.2, -.1, 0, .1, .2]))
    ax.tick_params(axis="x",length=2.8,pad=5)
    ax.legend(loc="lower left", bbox_to_anchor=(-.07, 1.04), ncol=2, handlelength=1.45,
              columnspacing=1.05, fontsize=7.35, handletextpad=.4, frameon=False, borderaxespad=0)


def render(source, stem):
    counts = pd.read_csv(source/"figure_s5_pilot_head_counts.csv")
    curvature = pd.read_csv(source/"figure_s5_chroma_curvature.csv")
    assert counts.shape[0] == 4 and curvature.shape[0] == 6
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":8, "axes.labelsize":8.2,
                         "axes.labelcolor":INK, "xtick.color":INK, "ytick.color":INK,
                         "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.65,
                         "axes.edgecolor":RULE, "axes.axisbelow":True, "pdf.fonttype":42,
                         "svg.fonttype":"none","svg.hashsalt":"azami-figure-s5"})
    fig = plt.figure(figsize=(7.2,3.18), facecolor="white")
    ax1 = fig.add_axes([.136,.233,.306,.51])
    ax2 = fig.add_axes([.585,.233,.373,.51])
    for ax in (ax1, ax2):
        ax.tick_params(length=3, width=.65)
    draw_counts(ax1, counts)
    draw_curvature(ax2, curvature)
    for panel, x, label in [("a",.021,"Floret tissue assessment"),("b",.500,"Sensitivity of chroma curvature")]:
        fig.text(x,.927,panel,fontweight="bold",fontsize=11.2,color=INK)
        fig.text(x+.032,.927,label,fontweight="bold",fontsize=10.2,color=INK)
    fig.text(.053,.864,"Three observations per group, one per chroma stratum",fontsize=7.55,color=RULE)
    fig.text(.532,.864,"Filter excludes heads with >50% yellow in the floral mask",fontsize=7.55,color=RULE)
    fig.savefig(stem.with_suffix(".pdf"), metadata={"Title":"Floret assessment and chroma-curvature sensitivity in Cirsium vulgare"})
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=450)
    plt.close(fig)


if __name__ == "__main__":
    default = Path(__file__).resolve().parent
    p=ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=default)
    p.add_argument("--out",type=Path,default=default/"Figure_S5_chroma_measurement_audit")
    a=p.parse_args()
    render(a.data,a.out)
