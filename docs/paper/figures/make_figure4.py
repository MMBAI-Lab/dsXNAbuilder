# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""Figure 4: the MD use case (run after docs/paper/md/analyze_md.py)."""
import json, os, subprocess, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np

sys.path.insert(0, "docs/paper/md")
from systems import SYSTEMS                           # the duplexes exactly as they were typed

R = "docs/paper/md/results"
R24 = "docs/paper/md/results-ol24"   # the gapmer repeated with OL24
D = "docs/paper/figures"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300,
                     "svg.fonttype": "none"})        # editable SVG text
SYS = [("dickerson", "Dickerson–Drew B-DNA", "#3A6EA5"),
       ("gapmer", "LNA/PS gapmer : RNA", "#C8553D"),
       ("sirna", "2′-OMe/2′-F/PS siRNA", "#2E9E5B")]
LS = {"dickerson": "-", "gapmer": "--", "sirna": ":"}
SHORT = {"dickerson": "dodecamer", "gapmer": "gapmer", "sirna": "siRNA"}
CLASS_COL = {"DNA": "#3A6EA5", "RNA": "#8c564b", "LNA": "#C8553D", "2'-OMe": "#2E9E5B",
             "2'-F": "#9467bd", "MOE": "#e377c2"}


def main():
    fig = plt.figure(figsize=(7.1, 5.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.25], hspace=0.38, wspace=0.32)
    ax = fig.add_subplot(gs[0, :2])
    summ = {}
    for name, label, col in SYS:
        f = f"{R}/{name}/series.npz"
        if not os.path.exists(f):
            continue
        s = np.load(f)
        summ[name] = json.load(open(f"{R}/{name}/summary.json"))
        ax.plot(s["t"], s["rmsd"], lw=0.4, color=col, alpha=0.35)
        w = 10                                        # 1-ns running mean (100-ps frames)
        ax.plot(s["t"][w - 1:], np.convolve(s["rmsd"], np.ones(w) / w, "valid"), lw=1.1,
                color=col, label=label)
    ax.set_xlabel("time (ns)"); ax.set_ylabel("RMSD to built model (Å)")
    ax.set_ylim(0, 6.2)
    ax.legend(frameon=False, fontsize=7, loc="upper right", handlelength=1.5)
    ax.text(-0.06, 1.02, "a", transform=ax.transAxes, fontsize=11, fontweight="bold")
    # b: pseudorotation phase by sugar class
    axb = fig.add_subplot(gs[0, 2])
    bins = np.linspace(0, 360, 37)
    x = 0.5 * (bins[1:] + bins[:-1])
    for name, _, _ in SYS:
        f = f"{R}/{name}/series.npz"
        if not os.path.exists(f):
            continue
        s = np.load(f)
        for k in s.files:
            if k.startswith("pucker_"):
                cl = k[7:]
                h, _ = np.histogram(s[k], bins=bins, density=True)
                # the DNA gap is the only class run with two DNA force fields; its two
                # curves carry the comparison, so they are drawn heavier and side by side
                gap = (name, cl) == ("gapmer", "DNA")
                tag = f"{SHORT[name]}, OL15" if gap else SHORT[name]
                axb.plot(x, h, color=CLASS_COL.get(cl, "k"), lw=1.4 if gap else 0.9,
                         ls=LS[name], label=f"{cl.replace(chr(39), chr(8242))} ({tag})")
                f24 = f"{R24}/{name}/series.npz"
                if gap and os.path.exists(f24):
                    h24, _ = np.histogram(np.load(f24)["pucker_DNA"], bins=bins, density=True)
                    axb.plot(x, h24, color=CLASS_COL[cl], lw=1.4, ls="-.",
                             label=f"{cl} ({SHORT[name]}, OL24)")
    axb.axvspan(0, 90, color="#eeeeee", zorder=0); axb.axvspan(270, 360, color="#eeeeee", zorder=0)
    axb.set_xlabel("pseudorotation phase P (°)"); axb.set_ylabel("density")
    axb.set_xticks([0, 90, 180, 270, 360])
    axb.text(45, 1.0, "N", transform=axb.get_xaxis_transform(), ha="center", va="bottom", fontsize=7)
    axb.text(180, 1.0, "S", transform=axb.get_xaxis_transform(), ha="center", va="bottom", fontsize=7)
    axb.legend(frameon=False, fontsize=6.3, loc="upper right", handlelength=2.4,
               labelspacing=0.3, borderaxespad=0.2)
    axb.text(-0.2, 1.02, "b", transform=axb.transAxes, fontsize=11, fontweight="bold")
    # c: snapshots
    for k, (name, label, col) in enumerate(SYS):
        img = f"{D}/render_md_{name}.png"
        axc = fig.add_subplot(gs[1, k])
        if os.path.exists(img):
            axc.imshow(mpimg.imread(img))
        axc.axis("off")
        axc.set_title(label, fontsize=7.5)
        # the two strands as the user types them, under each structure (AM: name the duplexes)
        req = SYSTEMS[name]
        for row, strand in enumerate((req["top"], req["bottom"])):
            axc.text(0.5, -0.015 - 0.055 * row, strand, transform=axc.transAxes, ha="center",
                     va="top", family="monospace", color="#333333",
                     fontsize=min(4.4, 4.4 * 46 / len(strand)))
        if k == 0:
            axc.text(-0.2, 1.02, "c", transform=axc.transAxes, fontsize=11, fontweight="bold")
    fig.savefig(f"{D}/figure4.png", bbox_inches="tight"); fig.savefig(f"{D}/figure4.pdf", bbox_inches="tight")
    fig.savefig(f"{D}/figure4.svg", bbox_inches="tight", metadata={"Date": None})
    json.dump(summ, open(f"{R}/all_summaries.json", "w"), indent=1)


if __name__ == "__main__":
    main()
