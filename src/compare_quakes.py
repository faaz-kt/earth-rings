# %% [markdown]
# # Three earthquakes, one football mode
#
# The 8-day 0S2 stacks of Tohoku 2011, Maule (Chile) 2010 and Sumatra 2004, with the
# resolved singlets marked and first-order theory as dotted lines. The m = 0 singlet
# shows only for Sumatra, the one source far from the m = 0 pattern's nodal line.

# %%
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ringing as R

ROOT = Path(__file__).resolve().parents[1]
UHZ = R.UHZ
BG, FG, MUTED, ACC = "#0b1020", "#e8ecf4", "#8d96ad", "#ff7a59"
EVENTS = [("tohoku2011", "Tohoku 2011 · M9.1 · 38.3°N", "#5cc8ff"),
          ("chile2010", "Maule 2010 · M8.8 · 35.9°S", "#b38cff"),
          ("sumatra2004", "Sumatra 2004 · M9.1 · 3.3°N", "#7ee0a1")]

fig, axes = plt.subplots(3, 1, figsize=(9, 7.6), sharex=True, facecolor=BG)
b, c, f0 = R.SPLIT_B, -0.267e-3, R.PREM["0S2"][0] / UHZ
for ax, (ev, label, col) in zip(axes, EVENTS):
    z = np.load(ROOT / "results" / ev / "spectra.npz")
    r = json.load(open(ROOT / "results" / ev / "results.json"))
    t2 = r["T2_T3"]["8"]
    f, s = z["f8"] / UHZ, z["stack8"]
    s = s / s.max()
    ax.set_facecolor(BG)
    for sp in ax.spines.values():
        sp.set_color("#2a3350")
    ax.tick_params(colors=MUTED, labelsize=9)
    for m in range(-2, 3):
        fm = f0 * (1 + b * m + c * m * m)
        ax.axvline(fm, color=MUTED, ls=":", lw=0.9)
        if ax is axes[0]:
            ax.text(fm, 1.27, "m=0" if m == 0 else f"m={m:+d}", color=MUTED, ha="center", fontsize=8,
                    bbox=dict(facecolor=BG, edgecolor="none", pad=1))
    ax.fill_between(f, s, color=col, alpha=0.18, lw=0)
    ax.plot(f, s, color=col, lw=1.8)
    for p in t2["peaks_uHz"]:
        ax.plot(p, np.interp(p, f, s), "o", color=ACC, ms=5)
    ax.set_ylim(0, 1.36 if ax is axes[0] else 1.25); ax.set_xlim(292, 326)
    ax.text(0.01, 0.9, label, transform=ax.transAxes, color=FG, fontsize=10, va="top",
            bbox=dict(facecolor=BG, edgecolor="none", pad=2))
    ax.text(0.99, 0.9, f"{len(t2['good_signal'])} stations · {t2['n_peaks']} singlets · width {t2.get('width_uHz', float('nan')):.2f} µHz",
            transform=ax.transAxes, color=MUTED, fontsize=9, va="top", ha="right",
            bbox=dict(facecolor=BG, edgecolor="none", pad=2))
axes[-1].set_xlabel("Frequency (µHz)", color=MUTED)
axes[1].set_ylabel("0S2 amplitude (scaled)", color=MUTED)
fig.text(0.07, 0.965, "One football mode, three earthquakes", color=FG, fontsize=14, weight="bold")
fig.text(0.07, 0.935, "Dotted: first-order rotation + ellipticity theory (width 18.44 µHz). Orange: resolved singlets.",
         color=MUTED, fontsize=9)
fig.subplots_adjust(left=0.07, right=0.98, top=0.9, bottom=0.08, hspace=0.12)
out = ROOT / "media" / "three_quakes_0S2.png"
fig.savefig(out, dpi=150, facecolor=BG)
print("saved", out)
