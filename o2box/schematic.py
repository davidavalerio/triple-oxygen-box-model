"""The box model as a drawing, after Figure 5 of the thesis, with each correction
marked where it acts and shown as it was in 2021 and as it is now. Bar widths come
from the flux budget.

Usage: uv run python -m o2box.schematic   (writes outputs/schematic.png)
"""
from __future__ import annotations

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

from .budget import BudgetInputs, budget
from .update import SECOND_ROUND

OUT = pathlib.Path(__file__).resolve().parent.parent / "outputs"
INK, INK2 = "#191919", "#5c5c5c"
ROUND = {1: "#1f5fae", 2: "#b8420f"}
BOX = {"strat": "#efe8bd", "trop": "#d3eefa", "land": "#d5ead6", "sea": "#d2dff0"}
EDGE = {"strat": "#a8982c", "trop": "#3f9dc4", "land": "#2b7f36", "sea": "#3a68a0"}
MEHLER = 0.158   # share of marine gross production at which the Rice frame meets air
W, H = 10.0, 10.65


def box(ax, x, y, w, h, key, title):
    ax.add_patch(Rectangle((x, y), w, h, fc=BOX[key], ec=EDGE[key], lw=1.4))
    ax.text(x + 0.18, y + h - 0.15, title, ha="left", va="top", fontsize=13, weight="bold", color=INK)


def mark(ax, x, y, n):
    ax.add_patch(Circle((x, y), 0.12, fc=ROUND[n], ec="white", lw=1, zorder=5))
    ax.text(x, y - 0.008, str(n), ha="center", va="center", fontsize=8.5, color="white", weight="bold", zorder=6)


def note(ax, x, y, n, title, was, now):
    """A correction: which round, what it is, and the 2021 and present versions."""
    mark(ax, x + 0.12, y - 0.09, n)
    ax.text(x + 0.32, y, title, va="top", fontsize=9.5, weight="bold", color=INK)
    ax.text(x + 0.32, y - 0.24, "2021: " + was, va="top", fontsize=9, color=INK2, linespacing=1.25)
    lines = was.count("\n") + 1
    ax.text(x + 0.32, y - 0.24 - 0.185 * lines, "Now: " + now, va="top", fontsize=9, color=ROUND[n],
            weight="bold", linespacing=1.25)


def arrow(ax, x, y0, y1, dashed=False):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=11, lw=1.4, color=INK,
                                 ls=(0, (4, 3)) if dashed else "-", shrinkA=0, shrinkB=0))


def bar(ax, x, y, w, parts, h=0.36, narrow=0.5):
    """A horizontal bar; parts are (share, color, label)."""
    for share, color, label in parts:
        ax.add_patch(Rectangle((x, y), w * share, h, fc=color, ec="white", lw=1.2))
        ax.text(x + w * share / 2, y + h / 2, label, ha="center", va="center", color="white", weight="bold",
                fontsize=8.5 if w * share > narrow else 7.5, linespacing=1.05)
        x += w * share


def main():
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, W), ylim=(0, H))
    ax.axis("off")

    # Stratosphere
    box(ax, 0.2, 9.1, 9.6, 1.37, "strat", "Stratosphere")
    note(ax, 0.4, 9.95, 1, "CO$_2$ + O($^1$D)", "CO$_2$ counted with one oxygen", "counted with two")
    note(ax, 3.55, 9.95, 1, "Heavy Ozone + O($^1$D)", "half the rate of light ozone", "the same rate")
    note(ax, 6.6, 9.95, 2, "Heavy O($^1$D) Meeting CO$_2$", "4.8 ‰ too low", "corrected")

    # Mixing
    for x, up, dash in ((0.6, False, False), (0.95, False, True), (2.35, True, False), (2.7, True, True)):
        arrow(ax, x, *((7.95, 9.1) if up else (9.1, 7.95)), dash)
    ax.text(1.65, 8.52, "Mixing", ha="center", va="center", fontsize=10.5, color=INK)
    note(ax, 3.55, 8.83, 2, "Δ′$^{17}$O Flux Carried Down by CO$_2$ (‰ mol yr$^{-1}$)",
         "7.4 × 10$^{15}$ one way, from tuning to CO$_2$",
         "4.27 × 10$^{15}$ net, as measured\n         (3.08 × 10$^{15}$ if scaled to 267 ppm CO$_2$)")

    # Troposphere
    box(ax, 0.2, 7.05, 9.6, 0.9, "trop", "Troposphere")
    ax.text(9.6, 7.5, "δ′$^{18}$O of O$_2$: held at its measured value\nΔ′$^{17}$O of O$_2$: what the model predicts",
            ha="right", va="center", fontsize=9.5, color=INK, linespacing=1.4)

    # Exchange with the biosphere
    for x, up, dash in ((0.6, True, False), (1.35, False, False), (2.1, False, True), (2.4, True, True),
                        (7.6, False, True), (7.9, True, True), (8.65, True, False), (9.4, False, False)):
        arrow(ax, x, *((5.75, 7.05) if up else (7.05, 5.75)), dash)
    for x, s in ((0.78, "P"), (1.53, "R"), (8.83, "P"), (9.2, "R")):
        ax.text(x, 6.4, s, ha="center", va="center", fontsize=11, color=INK)
    note(ax, 3.0, 6.78, 2, "CO$_2$–H$_2$O Exchange Exponent", "0.528, the reference slope", "0.5229, measured")

    # Land
    fl = budget(MEHLER, SECOND_ROUND.budget, SECOND_ROUND.mehler)
    pr_2021 = budget(0, BudgetInputs())["terrestrial"]["PR"]
    box(ax, 0.2, 0.75, 4.7, 5.0, "land", "Terrestrial Biosphere/Hydrosphere")
    mark(ax, 0.52, 5.1, 2)
    ax.text(0.72, 5.19, "Source of Leaf Water", va="top", fontsize=9.5, weight="bold", color=INK)
    y = 4.45
    for x, w, s, new in ((0.4, 0.95, "Ocean\nWater", 0), (1.75, 1.45, "Precipitation\n−7.9 ‰", 1), (3.6, 1.1, "Leaf\nWater", 0)):
        ax.add_patch(Rectangle((x, y - 0.24), w, 0.48, fc="white", ec=ROUND[2] if new else INK2, lw=2 if new else 1))
        ax.text(x + w / 2, y, s, ha="center", va="center", fontsize=9, color=ROUND[2] if new else INK,
                weight="bold" if new else "normal", linespacing=1.15)
    for a, b in ((1.35, 1.75), (3.2, 3.6)):
        ax.add_patch(FancyArrowPatch((a, y), (b, y), arrowstyle="-|>", mutation_scale=11, lw=1.8, color=ROUND[2],
                                     shrinkA=0, shrinkB=0))
    ax.add_patch(FancyArrowPatch((0.87, y - 0.24), (4.15, y - 0.24), connectionstyle="arc3,rad=0.13",
                                 arrowstyle="-|>", mutation_scale=11, lw=1.3, color=INK2, ls=(0, (1.5, 2)),
                                 shrinkA=0, shrinkB=1))
    ax.text(2.5, 3.82, "2021: straight from ocean water", ha="center", va="top", fontsize=9, color=INK2)
    ax.text(0.72, 3.55, "Transpiration exponent 0.5154 → 0.5168", va="top", fontsize=9, color=ROUND[2], weight="bold")

    mark(ax, 0.52, 3.03, 1)
    ax.text(0.72, 3.12, "O$_2$ Uptake, With $^{18}$ε of Each Pathway", va="top", fontsize=9.5, weight="bold", color=INK)
    t, tot = fl["terrestrial"], fl["gop_t"]
    ax.text(0.4, 2.61, "2021", va="center", fontsize=9, color=INK2)
    bar(ax, 0.87, 2.43, 3.85, [(1, "#8a8a8a", "All Uptake Together, 17 ‰")])
    ax.text(0.4, 2.12, "Now", va="center", fontsize=9, color=ROUND[1], weight="bold")
    bar(ax, 0.87, 1.89, 3.85, [((t["COX"] + t["AOX"]) / tot, "#24692e", "Dark Respiration\n19–27 ‰"),
                               (t["PR"] / tot, "#4d8a2f", "Photoresp.\n21 ‰"),
                               (t["MRt"] / tot, "#7a6a1c", "M\n11‰")], h=0.46)
    note(ax, 0.4, 1.62, 2, "Photorespiration (mol O$_2$ yr$^{-1}$)", f"{pr_2021/1e15:.1f} × 10$^{{15}}$",
         f"{t['PR']/1e15:.1f} × 10$^{{15}}$, by C$_2$-cycle stoichiometry")

    # Ocean
    m, tot = fl["marine"], fl["gop_m"]
    x0 = 5.1
    box(ax, x0, 0.75, 4.7, 5.0, "sea", "Marine Biosphere/Hydrosphere")
    mark(ax, x0 + 0.32, 5.1, 2)
    ax.text(x0 + 0.52, 5.19, "Mehler-Like O$_2$ in Gross Production", va="top", fontsize=9.5, weight="bold", color=INK)
    ax.text(x0 + 0.2, 4.68, "2021", va="center", fontsize=9, color=INK2)
    bar(ax, x0 + 0.67, 4.5, 3.85, [(0.7, "#8a8a8a", "Measured Production"), (0.3, "#b8420f", "Added")])
    # now: the Mehler-like part is an inset within the measured bar
    ax.text(x0 + 0.2, 4.14, "Now", va="center", fontsize=9, color=ROUND[2], weight="bold")
    w = 3.85 * 0.7
    ax.add_patch(Rectangle((x0 + 0.67, 3.96), w, 0.36, fc="#2f5f9e", ec="white", lw=1.2))
    ax.text(x0 + 0.67 + 0.33 * w, 4.14, "Measured Production", ha="center", va="center", fontsize=8.5, color="white",
            weight="bold")
    ax.add_patch(Rectangle((x0 + 0.67 + 0.68 * w, 4.02), 0.29 * w, 0.24, fc="#b8420f", ec="white", lw=1))
    ax.text(x0 + 0.67 + 0.825 * w, 4.14, "Included", ha="center", va="center", fontsize=8.5, color="white", weight="bold")
    ax.text(x0 + 0.67, 3.8, "Mehler-like O$_2$ in orange; lengths are illustrative.", va="top", fontsize=8.5, color=INK2)

    mark(ax, x0 + 0.32, 3.03, 1)
    ax.text(x0 + 0.52, 3.12, "O$_2$ Uptake, With $^{18}$ε of Each Pathway", va="top", fontsize=9.5, weight="bold", color=INK)
    ax.text(x0 + 0.2, 2.61, "2021", va="center", fontsize=9, color=INK2)
    bar(ax, x0 + 0.67, 2.43, 3.85, [(1, "#8a8a8a", "All Uptake Together, 24 ‰")])
    ax.text(x0 + 0.2, 2.12, "Now", va="center", fontsize=9, color=ROUND[1], weight="bold")
    bar(ax, x0 + 0.67, 1.89, 3.85, [((m["COX"] + m["AOX"]) / tot, "#2f5f9e", "Dark Respiration\n19–27 ‰"),
                                    (m["MRm"] / tot, "#b8420f", "Mehler\n9.6 ‰")], h=0.46)
    note(ax, x0 + 0.2, 1.62, 2, "Dark Respiration θ, Rice Frame", "0.520", "0.5196 (used on land too)")

    # Key
    y = 0.42
    arrow_kw = dict(arrowstyle="-|>", mutation_scale=11, lw=1.4, color=INK, shrinkA=0, shrinkB=0)
    ax.add_patch(FancyArrowPatch((0.25, y), (0.75, y), **arrow_kw))
    ax.text(0.85, y, "O$_2$", va="center", fontsize=9, color=INK)
    ax.add_patch(FancyArrowPatch((1.3, y), (1.8, y), ls=(0, (4, 3)), **arrow_kw))
    ax.text(1.9, y, "CO$_2$", va="center", fontsize=9, color=INK)
    ax.text(2.5, y, "P Photosynthesis   R Respiration   M Mehler Reaction", va="center", fontsize=9, color=INK)
    mark(ax, 6.55, y, 1)
    ax.text(6.75, y, "First-Round Correction", va="center", fontsize=9, color=INK)
    mark(ax, 8.4, y, 2)
    ax.text(8.6, y, "Second Round", va="center", fontsize=9, color=INK)
    ax.text(0.25, 0.13, "Uptake bars are shares of each box's uptake, drawn at the 16 % Mehler-like share where the Rice frame "
            "meets air at the measured flux.", va="center", fontsize=8.5, color=INK2)

    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "schematic.png", dpi=200, facecolor="white", bbox_inches=None)
    plt.close(fig)


if __name__ == "__main__":
    main()
