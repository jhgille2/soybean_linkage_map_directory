"""Figures for the README (optional; needs matplotlib).

  figures/recombination_landscape_gnm2.png  consensus cM/Mb along each chromosome (1-Mb windows),
                                            range across maps shaded, Song et al. 2016 heterochromatin
                                            marked under the axis
  figures/marey_gnm2.png                    genetic vs physical position for every consensus input map

    python scripts/plot_landscape.py
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from common import CHROMS, DATA, ROOT  # noqa: E402

BLUE = "#257de0"        # series 1 (reference palette)
BAND = "#257de0"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
HET = "#b3b3b3"


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2); ax.spines[s].set_linewidth(0.6)
    ax.tick_params(colors=INK2, labelsize=7, width=0.6, length=2)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def landscape() -> None:
    w = pd.read_csv(DATA / "derived" / "recombination_windows_gnm2_1Mb.tsv", sep="\t")
    het = pd.read_csv(DATA / "reference" / "heterochromatin_song2016.tsv", sep="\t").set_index("chromosome")
    fig, axes = plt.subplots(5, 4, figsize=(12, 11), sharey=True)
    ymax = w.rate_cM_per_Mb.max() * 1.05
    for ax, ch in zip(axes.flat, CHROMS):
        g = w[w.chromosome == ch]
        x = (g.start + g.end) / 2e6
        ax.fill_between(x, g.rate_min_map, g.rate_max_map, color=BAND, alpha=0.15, linewidth=0)
        ax.plot(x, g.rate_cM_per_Mb, color=BLUE, linewidth=1.6)
        h = het.loc[ch]
        ax.axvspan(h.heterochromatin_start_bp / 1e6, h.heterochromatin_end_bp / 1e6, ymin=0, ymax=0.03,
                   color=HET, linewidth=0)
        ax.set_title(f"{ch}", fontsize=9, color=INK, loc="left")
        ax.set_xlim(0, g.end.max() / 1e6)
        ax.set_ylim(0, ymax)
        style(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("cM/Mb", fontsize=8, color=INK2)
    for ax in axes[-1]:
        ax.set_xlabel("Mb (Wm82.a2.v1)", fontsize=8, color=INK2)
    fig.suptitle("Soybean recombination rate, consensus of 11 maps (line) and range across maps (band); "
                 "grey bar = heterochromatin (Song et al. 2016)", fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = ROOT / "figures" / "recombination_landscape_gnm2.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=150, facecolor="white")
    print(f"  wrote {out.relative_to(ROOT)}")


def marey() -> None:
    k = pd.read_csv(DATA / "derived" / "marey_knots_gnm2.tsv.gz", sep="\t")
    w = pd.read_csv(DATA / "derived" / "recombination_windows_gnm2_1Mb.tsv", sep="\t")
    fig, axes = plt.subplots(5, 4, figsize=(12, 11))
    for ax, ch in zip(axes.flat, CHROMS):
        for mid, g in k[k.chromosome == ch].groupby("map_id"):
            ax.plot(g.pos_gnm2 / 1e6, g.cM, color=INK2, linewidth=0.6, alpha=0.5)
        c = w[w.chromosome == ch]
        ax.plot(c.end / 1e6, c.cM_end, color=BLUE, linewidth=2)
        ax.set_title(ch, fontsize=9, color=INK, loc="left")
        style(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("cM", fontsize=8, color=INK2)
    for ax in axes[-1]:
        ax.set_xlabel("Mb (Wm82.a2.v1)", fontsize=8, color=INK2)
    fig.suptitle("Genetic vs physical position: each consensus input map (grey) and the weighted consensus (blue)",
                 fontsize=10, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = ROOT / "figures" / "marey_gnm2.png"
    fig.savefig(out, dpi=150, facecolor="white")
    print(f"  wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    landscape()
    marey()
