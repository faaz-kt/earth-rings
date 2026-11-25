# %% [markdown]
# # Hero figure, sped-up audio and a "listen + watch" video for one earthquake
#
# Input: results.json and media_inputs.npz from analyse_event.py.
# Audio: one data sample (10 s of Earth time) becomes one audio sample, so at
# 22,050 samples/s the Earth is sped up 220,500x and three weeks last ~8 s.
# 0S2 (309 uHz) becomes a 68 Hz hum, 0S0 (814 uHz) a 180 Hz tone.

# %%
import argparse
import json
import subprocess
import sys
import wave
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt, spectrogram, resample_poly

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ringing as R

UHZ = R.UHZ
BG, FG, MUTED, ACC, ACC2 = "#0b1020", "#e8ecf4", "#8d96ad", "#ff7a59", "#5cc8ff"
LABELS = {"0S2": 309.28, "0S3": 468.56, "0S4": 647.07, "1S2": 679.9, "0S0": 814.66, "0S5": 840.0,
          "0S6": 1038.2, "1S0": 1631.34}
BIG = {"0S2", "0S3", "0S4", "0S0", "1S0"}


def style(ax):
    ax.set_facecolor(BG)
    for s in ax.spines.values():
        s.set_color("#2a3350")
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.xaxis.label.set_color(MUTED); ax.yaxis.label.set_color(MUTED)


def hero(res, z, title, out):
    fig = plt.figure(figsize=(13, 7.2), facecolor=BG)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.42, wspace=0.22,
                          left=0.06, right=0.97, top=0.86, bottom=0.09)
    # A: the whole spectrum
    ax = fig.add_subplot(gs[0, :]); style(ax)
    f, s = fgrid(z) / UHZ, z["stackA"]
    sel = (f > 200) & (f < 1700)
    ax.semilogy(f[sel], s[sel], color=FG, lw=0.9)
    top = s[sel].max()
    for name, fr in LABELS.items():
        if fr > 1700:
            continue
        i = np.argmin(abs(f - fr))
        h = s[max(i - 8, 0):i + 9].max()
        dx = {"0S0": -14, "0S5": 14}.get(name, 0)
        ax.annotate(name, (fr, h), (fr + dx, h * 2.2), color=ACC if name in BIG else MUTED, ha="center",
                    fontsize=10 if name in BIG else 8, arrowprops=dict(arrowstyle="-", color="#3a4566", lw=0.6))
    ax.set_xlim(200, 1700); ax.set_ylim(s[sel].min() * 0.8, top * 6)
    ax.set_xlabel("Frequency (µHz)   ·   0S2 = one swing every 54 min, 0S0 = every 20.5 min   ·   unlabelled peaks: other modes")
    ax.set_ylabel("Stacked amplitude")
    ax.set_title(f"A  ·  The Earth's ringing: 4 days of records from {res['window_A']['stations_used']} seismometers, "
                 "stacked", color=FG, loc="left", fontsize=11)

    # B: 0S2 split into singlets
    ax = fig.add_subplot(gs[1, 0]); style(ax)
    fb, sb = z["f8"] / UHZ, z["stack8"]
    ax.plot(fb, sb / sb.max(), color=ACC2, lw=1.8)
    b, c, f0 = R.SPLIT_B, -0.267e-3, R.PREM["0S2"][0] / UHZ
    for m in range(-2, 3):
        ax.axvline(f0 * (1 + b * m + c * m * m), color=MUTED, ls=":", lw=1)
        ax.text(f0 * (1 + b * m + c * m * m), 1.06, f"m={m:+d}" if m else "m=0", color=MUTED, ha="center", fontsize=8,
                bbox=dict(facecolor=BG, edgecolor="none", pad=1))
    t2 = res["T2_T3"]["8"] if "8" in res["T2_T3"] else res["T2_T3"][8]
    for p in t2["peaks_uHz"]:
        ax.plot(p, np.interp(p, fb, sb / sb.max()), "o", color=ACC, ms=6)
    ax.set_xlim(292, 326); ax.set_ylim(0, 1.15)
    ax.set_xlabel("Frequency (µHz)"); ax.set_ylabel("Amplitude (scaled)")
    w = t2.get("width_uHz")
    sub = (f"{t2['n_peaks']} singlets resolved" + (f" · width {w:.2f} µHz (theory {R.PRED_WIDTH / UHZ:.2f})" if w else ""))
    ax.set_title("B  ·  The football mode 0S2 splits: Earth's spin and flattening\n"
                 f"8-day stack, {len(t2['good_signal'])} stations · {sub}", color=FG, loc="left", fontsize=10)

    # C: 0S0 dying away
    ax = fig.add_subplot(gs[1, 1]); style(ax)
    q = res["T4"]["corrected"]
    tc = np.array(res["T4"]["window_centres_h"]) / 24
    amp = np.array(q["mean_decay"], dtype=float)
    ok = np.isfinite(amp)
    tc, amp = tc[ok], amp[ok]
    amp = amp / amp[0]
    ax.plot(tc, amp, "o", color=ACC, ms=4)
    f0s = R.PREM["0S0"][0]
    tt = np.linspace(tc.min(), tc.max(), 100)
    fit = np.polyfit(tc * 86400, np.log(amp), 1)
    ax.plot(tt, np.exp(np.polyval(fit, tt * 86400)), color=FG, lw=1.2, label=f"fit: Q = {q['Q']:.0f}")
    ax.plot(tt, amp[0] * np.exp(-np.pi * f0s * (tt - tc[0]) * 86400 / 5327), color=MUTED, ls="--", lw=1,
            label="PREM: Q = 5327")
    ax.set_xlabel("Days after the earthquake"); ax.set_ylabel("0S0 amplitude (relative)")
    ax.legend(frameon=False, labelcolor=FG, fontsize=9)
    ax.set_title(f"C  ·  The breathing mode 0S0 fades slowly\nQ = {q['Q']:.0f} "
                 f"(95% {q['lo95']:.0f}–{q['hi95']:.0f}), {q['stations']} stations", color=FG, loc="left", fontsize=10)

    fig.text(0.06, 0.95, "THE EARTH RINGS LIKE A BELL", color=FG, fontsize=20, weight="bold")
    fig.text(0.06, 0.91, title + "  ·  open IRIS/EarthScope data (IU, II networks)", color=MUTED, fontsize=11)
    fig.savefig(out, dpi=150, facecolor=BG)
    plt.close(fig)


def fgrid(z):
    """Frequency axis of the 4-day stack (stored as its ends to keep the pack small)."""
    if "fA" in z.files:
        return z["fA"]
    return np.linspace(float(z["fA0"]), float(z["fA1"]), int(z["nA"]))


def trace(z):
    """The audio station's record on a 10 s grid (the slim pack stores it band-passed at 100 s)."""
    if "audio_x" in z.files:
        return z["audio_x"].astype(float), float(z["dt"])
    y = z["audio_i16"].astype(float) / 32000 * float(z["audio_scale"])
    k = int(round(float(z["audio_dt"]) / 10.0))
    return resample_poly(y, k, 1), 10.0


def write_wav(path, x, rate):
    y = np.int16(np.clip(x, -1, 1) * 32000)
    with wave.open(str(path), "wb") as w:
        w.setnchannels(1); w.setsampwidth(2); w.setframerate(rate); w.writeframes(y.tobytes())


def audio(z, out_dir, start_h=0.0):
    x, dt = trace(z)
    sos = butter(4, [0.2e-3, 2e-3], btype="bandpass", fs=1 / dt, output="sos")   # the free-oscillation band
    y = sosfiltfilt(sos, x)[int(start_h * 3600 / dt):]
    y = np.sign(y) * np.abs(y) ** 0.35          # loudness compression so the faint ringing is audible
    y /= np.percentile(np.abs(y), 99.9)
    n = len(y); fade = np.ones(n); k = int(0.01 * n); fade[:k] = np.linspace(0, 1, k); fade[-5 * k:] = np.linspace(1, 0, 5 * k)
    full = out_dir / "earth_rings_220000x.wav"
    write_wav(full, 0.9 * y * fade, 22050)
    # 0S2 alone, 2x faster still (441,000x): a 136 Hz hum that beats because of the splitting
    sos2 = butter(4, [280e-6, 340e-6], btype="bandpass", fs=1 / dt, output="sos")
    y2 = sosfiltfilt(sos2, x)[int(5 * 3600 / dt):]
    y2 /= np.max(np.abs(y2))
    k2 = len(y2) // 50
    y2[:k2] *= np.linspace(0, 1, k2); y2[-k2:] *= np.linspace(1, 0, k2)
    foot = out_dir / "football_mode_441000x.wav"
    write_wav(foot, 0.9 * y2, 44100)
    return full, foot, y, dt


def video(y, dt, wav, out, station, title):
    """Spectrogram with a moving playhead, plus the audio: watch and hear the ringing."""
    f, t, S = spectrogram(y, fs=1 / dt, nperseg=4096, noverlap=3900)
    sel = (f > 0.2e-3) & (f < 2e-3)
    fig, ax = plt.subplots(figsize=(9.6, 5.4), facecolor=BG)
    style(ax)
    ax.pcolormesh(t / 86400, f[sel] / UHZ, 10 * np.log10(S[sel] + 1e-30), shading="auto", cmap="magma",
                  vmin=np.percentile(10 * np.log10(S[sel] + 1e-30), 40))
    for name in ("0S2", "0S3", "0S4", "0S0", "1S0"):
        ax.text(0.2, LABELS[name], name, color="white", fontsize=9, va="center")
    ax.set_xlabel("Days after the earthquake"); ax.set_ylabel("Frequency (µHz)")
    ax.set_title(f"{title} · station {station} · each line is one way the planet vibrates", color=FG, fontsize=10)
    fig.tight_layout()
    tmp = Path("/tmp/earth_rings_video"); tmp.mkdir(exist_ok=True)
    dur = len(y) / 22050
    fps = 25
    line = ax.axvline(0, color=ACC2, lw=1.5)
    for k in range(int(dur * fps)):
        line.set_xdata([k / fps / dur * t[-1] / 86400] * 2)
        fig.savefig(tmp / f"v{k:04d}.png", dpi=100, facecolor=BG)
    plt.close(fig)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", str(tmp / "v%04d.png"),
                    "-i", str(wav), "-c:v", "libx264", "-preset", "veryfast", "-pix_fmt", "yuv420p",
                    "-c:a", "aac", "-b:a", "160k", "-shortest", str(out)], check=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("results_dir"); ap.add_argument("out_dir"); ap.add_argument("--title", default="2011 Tohoku-oki M9.1")
    a = ap.parse_args()
    rd, od = Path(a.results_dir), Path(a.out_dir); od.mkdir(parents=True, exist_ok=True)
    res = json.load(open(rd / "results.json"))
    z = np.load(rd / ("media_inputs.npz" if (rd / "media_inputs.npz").exists() else "media_small.npz"))
    hero(res, z, a.title, od / "hero.png")
    full, foot, y, dt = audio(z, od)
    video(y, dt, full, od / "listen_and_watch.mp4", str(z["audio_station"]), a.title)
    print("saved to", od)
