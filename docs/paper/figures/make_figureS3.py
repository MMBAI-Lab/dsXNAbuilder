# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""Supplementary Figure S3: distributions of the base-pair step parameters of the
MD use case (run after docs/paper/md/analyze_md.py).

One panel per parameter, one curve per system, with the value of the fiber model
each duplex was built on as a dashed line. Figure 4 shows the average behaviour;
this one shows how wide each distribution is around it.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = "docs/paper/md/results"
D = "docs/paper/figures"
MODELS = "data/fiber_models.json"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300, "svg.fonttype": "none"})
SYS = [("dickerson", "Dickerson–Drew B-DNA (#4)", "#3A6EA5", 4),
       ("gapmer", "LNA/PS gapmer : RNA (#22)", "#C8553D", 22),
       ("sirna", "2′-OMe/2′-F/PS siRNA (#20)", "#2E9E5B", 20)]
# name, unit, column of step_params in fiber_models.json, bin range
PARAMS = [("Shift", "Å", 0, (-2.5, 2.5)), ("Slide", "Å", 1, (-4.0, 1.5)),
          ("Rise", "Å", 2, (2.2, 4.4)), ("Tilt", "°", 3, (-15, 15)),
          ("Roll", "°", 4, (-15, 30)), ("Twist", "°", 5, (10, 50))]


def read_steps(name):
    """Step parameters of one system, as analyze_md.py left them (steps it could
    not measure are NaN)."""
    s = np.load(f"{R}/{name}/series.npz")
    return {k: s[f"step_{k}"] for k, *_ in PARAMS}


def main():
    models = json.load(open(MODELS))["models"]
    data = {name: read_steps(name) for name, *_ in SYS
            if os.path.exists(f"{R}/{name}/series.npz")}
    if not data:
        raise SystemExit("no series.npz; run docs/paper/md/analyze_md.py first")
    fig, axes = plt.subplots(2, 3, figsize=(7.1, 4.0))
    for ax, (par, unit, col, (lo, hi)) in zip(axes.ravel(), PARAMS):
        bins = np.linspace(lo, hi, 61)
        for name, label, colour, mid in SYS:
            if name not in data:
                continue
            v = data[name][par]
            ax.hist(v[np.isfinite(v)], bins=bins, density=True, histtype="step",
                    color=colour, lw=1.0, label=label)
            steps = models[str(mid)]["step_params"]
            ref = float(np.mean([s[col] for s in steps]))
            ax.axvline(ref, color=colour, ls=(0, (4, 2)), lw=0.8, alpha=0.9)
        ax.set_xlabel(f"{par} ({unit})")
        ax.set_ylabel("density")
        ax.set_yticks([])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=7.2, ncol=3, loc="upper center",
               bbox_to_anchor=(0.5, 1.05), handlelength=1.6)
    fig.text(0.5, -0.03, "Dashed lines: the value of the fiber model each duplex was built on.",
             ha="center", fontsize=7)
    fig.tight_layout(h_pad=1.4, w_pad=1.2)
    for ext in ("png", "pdf"):
        fig.savefig(f"{D}/figureS3.{ext}", bbox_inches="tight")
    fig.savefig(f"{D}/figureS3.svg", bbox_inches="tight", metadata={"Date": None})
    stats = {name: {par: [float(np.nanmean(data[name][par])), float(np.nanstd(data[name][par]))]
                    for par, *_ in PARAMS} for name in data}
    json.dump(stats, open(f"{R}/step_distributions.json", "w"), indent=1)
    for name, s in stats.items():
        print(name, " ".join(f"{p} {m:6.2f}+-{sd:4.2f}" for p, (m, sd) in s.items()))
    print("->", f"{D}/figureS3.png")


if __name__ == "__main__":
    main()
