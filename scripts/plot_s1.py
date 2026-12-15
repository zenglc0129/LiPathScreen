"""Draw the seven historical low-spread development cases from cached profiles."""
from collections import defaultdict
import csv
from pathlib import Path

from plot_protocol import save, theme, NAVY, GRAY, TEAL, BRICK
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CASES = tuple(f"P{i:02d}" for i in range(1, 8))
BANDS = ("A", "B", "IDPP")
MODELS = ("mp", "omat", "chgnet")
STYLES = {
    "mp": dict(color=TEAL, marker="o", linestyle="-", markersize=3.2, label="MACE-MP"),
    "omat": dict(color=BRICK, marker="s", linestyle="--", markersize=2.7, label="MACE-OMAT"),
    "chgnet": dict(color="#6454A3", marker="^", linestyle="-.", markersize=2.6, label="CHGNet"),
    "dft": dict(color="#192631", marker="D", markerfacecolor="white", linestyle="-",
                markersize=2.8, label="DFT on A"),
}
REFERENCE = dict(color=GRAY, linestyle=(0, (2, 3)), linewidth=0.85)


def read_profiles():
    profiles = defaultdict(dict)
    case_events = defaultdict(set)
    with (ROOT / "evidence/dev_profiles.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            case, band, model = row["case"], row["band"], row["model"]
            if case not in CASES:
                continue
            case_events[case].add(row["event_id"])
            n = 5 if band == "A" else 7
            j = int(row["image"])
            key = case, band, model
            if int(row["n"]) != n or j not in range(n) or j in profiles[key]:
                raise ValueError("Inconsistent sample grid or duplicate image")
            profiles[key][j] = float(row["energy_eV"])
    expected = {(case, band, model) for case in CASES for band in BANDS
                for model in ((*MODELS, "dft") if band == "A" else MODELS)}
    if set(profiles) != expected or any(len(case_events[c]) != 1 for c in CASES):
        raise ValueError("Incomplete development case roster or model profiles")
    curves = {}
    for key, points in profiles.items():
        n = 5 if key[1] == "A" else 7
        if set(points) != set(range(n)):
            raise ValueError("Incomplete image grid")
        values = np.asarray([points[j] for j in range(n)])
        if not np.isfinite(values).all() or values[0] != 0:
            raise ValueError("Nonfinite or nonrelative energy")
        curves[key] = values
    return curves


def supplemental():
    theme()
    curves = read_profiles()
    fig, axes = plt.subplots(7, 3, figsize=(6.44, 7.05), sharex=True, sharey="row")
    fig.subplots_adjust(left=0.158, right=0.986, bottom=0.073, top=0.896,
                        wspace=0.13, hspace=0.28)
    titles = ("A · Archived path", "B · Linear path", "IDPP path")
    for ax, title in zip(axes[0], titles):
        ax.set_title(title, pad=6, fontsize=9.2, color=NAVY)

    for i, case in enumerate(CASES):
        values = np.concatenate([y for k, y in curves.items() if k[0] == case])
        bottom, top = values.min(), values.max()
        pad = (top - bottom) * 0.13
        axes[i, 0].set_ylim(bottom - pad, top + pad)
        axes[i, 0].yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
        y = axes[i, 0].get_position().y0 + axes[i, 0].get_position().height / 2
        fig.text(0.043, y, case, ha="left", va="center", color=NAVY, fontsize=8.3, weight="bold")
        reference = curves[case, "A", "dft"].max()
        for j, band in enumerate(BANDS):
            ax = axes[i, j]
            if band != "A":
                ax.hlines(reference, 0, 1, zorder=1, **REFERENCE)
            models = (*MODELS, "dft") if band == "A" else MODELS
            for model in models:
                profile = curves[case, band, model]
                ax.plot(np.linspace(0, 1, len(profile)), profile, linewidth=1.0,
                        markeredgewidth=0.7, zorder=3, **STYLES[model])
            ax.set(xlim=(-0.035, 1.035), xticks=[0, 0.5, 1], xticklabels=["0", "0.5", "1"])
            ax.tick_params(length=2.1, width=0.6, pad=2, labelsize=8)
            ax.spines["bottom"].set_linewidth(0.6)
            ax.spines["left"].set_linewidth(0.6)
            ax.grid(axis="y", color="#DDE5E9", linewidth=0.48, zorder=0)
            ax.set_axisbelow(True)

    handles = [Line2D([], [], linewidth=1.1, markeredgewidth=0.7, **style)
               for style in STYLES.values()]
    handles.append(Line2D([], [], **REFERENCE, label="A DFT maximum"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.985), ncol=5,
               frameon=False, handlelength=1.8, handletextpad=0.37, columnspacing=0.95,
               fontsize=8.0, borderaxespad=0)
    fig.text(0.012, 0.485, "Energy relative to initial image (eV)", rotation=90,
             va="center", ha="left", fontsize=8.7, color=NAVY)
    fig.text(0.57, 0.0145, "Normalized image index", ha="center", fontsize=8.7, color=NAVY)
    save(fig, "FigS1_paired_profiles")


if __name__ == "__main__":
    supplemental()
