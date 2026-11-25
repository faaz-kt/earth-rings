# %% [markdown]
# # Animate the shapes of the "football" (0S2) and "breathing" (0S0) modes
#
# The surface of the Earth moves up and down as r = R (1 + e * Y(theta, phi) * cos(w t)).
# 0S0: Y is the same everywhere -> the whole planet swells and shrinks (period 20.5 min).
# 0S2 (m = 0 singlet): Y ~ (3 cos^2 theta - 1) -> the planet stretches into a rugby ball
# along one axis, then squashes into a pumpkin (period 53.9 min).
# The motion is hugely exaggerated: the real surface moves by millimetres or less.

# %%
import sys
import subprocess
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import TwoSlopeNorm

OUT = Path(__file__).resolve().parents[1] / "media"
FR = Path("/tmp") / "earth_rings_frames"
OUT.mkdir(exist_ok=True)
FR.mkdir(exist_ok=True)

th, ph = np.meshgrid(np.linspace(0, np.pi, 90), np.linspace(0, 2 * np.pi, 180), indexing="ij")
Y20 = 0.5 * (3 * np.cos(th) ** 2 - 1)
MODES = [
    ("0S0  ·  breathing mode  ·  20.5 min", np.ones_like(th), 0.18, 814.31e-6),
    ("0S2  ·  football mode  ·  53.9 min", Y20, 0.22, 309.28e-6),
]
BG = "#0b1020"
N = 240  # frames per loop
# One loop = 3 cycles of 0S2 and 8 of 0S0 (true ratio 2.63, so 0S0 runs ~1% fast; keeps the loop seamless)
CYCLES = [8, 3]


def draw(ax, shape, amp, phase, title):
    s = amp * shape * np.cos(phase)
    r = 1 + s
    x, y, z = r * np.sin(th) * np.cos(ph), r * np.sin(th) * np.sin(ph), r * np.cos(th)
    norm = TwoSlopeNorm(vcenter=0, vmin=-amp * 1.0, vmax=amp * 1.0)
    ax.plot_surface(x, y, z, facecolors=cm.RdBu_r(norm(s)), rstride=1, cstride=1,
                    linewidth=0, antialiased=False, shade=True)
    # faint latitude rings so the deformation is easy to see
    for lat in np.radians([-60, -30, 0, 30, 60]):
        t = np.pi / 2 - lat
        rr = 1 + amp * np.interp(t, th[:, 0], shape[:, 0]) * np.cos(phase)
        a = np.linspace(0, 2 * np.pi, 200)
        ax.plot(rr * np.sin(t) * np.cos(a), rr * np.sin(t) * np.sin(a), np.full_like(a, rr * np.cos(t)),
                color="white", lw=0.4, alpha=0.35)
    lim = 0.95
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
    ax.set_box_aspect((1, 1, 1)); ax.set_axis_off(); ax.view_init(elev=12, azim=35)
    ax.set_facecolor(BG)


def render():
    for k in range(N):
        fig = plt.figure(figsize=(8, 4.4), facecolor=BG)
        for j, (title, shape, amp, f) in enumerate(MODES):
            ax = fig.add_subplot(1, 2, j + 1, projection="3d")
            draw(ax, shape, amp, 2 * np.pi * CYCLES[j] * k / N, title)
        fig.text(0.5, 0.04, "Red = surface pushed out, blue = pulled in  ·  motion hugely exaggerated",
                 color="#aab", ha="center", fontsize=9)
        for j, (title, *_rest) in enumerate(MODES):
            fig.text(0.25 + 0.5 * j, 0.91, title, color="white", ha="center", fontsize=12)
        fig.subplots_adjust(0, 0.02, 1, 0.92, 0.0)
        fig.savefig(FR / f"f{k:04d}.png", dpi=110, facecolor=BG)
        plt.close(fig)


if __name__ == "__main__":
    render()
    mp4, gif = OUT / "mode_shapes.mp4", OUT / "mode_shapes.gif"
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "30", "-i", str(FR / "f%04d.png"), "-c:v", "libx264", "-preset", "veryfast",
                    "-pix_fmt", "yuv420p", "-vf", "scale=880:-2", str(mp4)], check=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "24", "-i", str(FR / "f%04d.png"),
                    "-vf", "scale=640:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse",
                    str(gif)], check=True)
    print("saved", mp4, gif)
