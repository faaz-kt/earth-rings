# %% [markdown]
# # Synthetic test: plant modes with known answers, check the pipeline finds them
#
# Fake "seismometer" records for 30 stations, 21 days long, sampled every 10 s.
# Planted: 0S0, 0S2 (split into 5 singlets), 0S3, 0S4, 0S5, 1S2, 1S0, plus Earth
# tides, coloured noise, gaps and one glitchy station. Then the PLAN.md tests are
# run exactly as they will be on real data.

# %%
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import sph_harm_y

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ringing as R

OUT = Path(__file__).resolve().parents[1] / "results" / "synthetic"
OUT.mkdir(parents=True, exist_ok=True)
UHZ, DAY, HOUR = R.UHZ, 86400.0, 3600.0
DT = 10.0
T_TOTAL = 21 * DAY
t = np.arange(0, T_TOTAL, DT)

# Planted truth. 0S2 singlets = observed values (Hafner & Widmer-Schnidrig 2013),
# so the planted splitting width (18.48 uHz) differs slightly from the prediction.
SINGLETS_0S2 = np.array([299.948, 304.612, 309.269, 313.840, 318.429]) * UHZ
TRUTH = {  # name: (freq Hz, Q, typical amplitude)
    "0S3": (468.55 * UHZ, 417, 0.8),
    "0S4": (646.80 * UHZ, 373, 0.8),
    "1S2": (679.90 * UHZ, 310, 0.3),
    "0S0": (814.39 * UHZ, 5600, 1.0),
    "0S5": (840.40 * UHZ, 356, 0.6),
    "1S0": (1631.36 * UHZ, 1200, 0.3),
}
Q_0S2 = 510
SRC = (np.radians(90 - 38.3), np.radians(142.4))  # Tohoku epicentre (colatitude, longitude)


def coloured_noise(n, rng, sigma):
    """Gaussian noise that is stronger at low frequency (like real long-period noise)."""
    w = rng.standard_normal(n)
    W = np.fft.rfft(w)
    f = np.fft.rfftfreq(n, DT)
    shape = np.ones_like(f)
    shape[1:] = (np.maximum(f[1:], 0.1e-3) / 1e-3) ** -0.5
    x = np.fft.irfft(W * shape, n)
    return sigma * x / x.std()


def make_station(rng, split=True, q0=TRUTH["0S0"][1], noise_sigma=1.0, equal=False):
    th = np.arccos(rng.uniform(-1, 1))
    ph = rng.uniform(0, 2 * np.pi)
    x = np.zeros_like(t)
    for name, (f, q, a0) in TRUTH.items():
        if name == "0S0":
            q = q0
        amp = a0 * rng.uniform(0.6, 1.2)
        x += amp * np.exp(-np.pi * f * t / q) * np.cos(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi))
    # 0S2: each singlet's strength depends on station and source position
    if split:
        for m, f in zip(range(-2, 3), SINGLETS_0S2):
            g = abs(sph_harm_y(2, m, *SRC) * np.conj(sph_harm_y(2, m, th, ph)))
            amp = 0.3 if equal else 0.45 * g / 0.1
            x += amp * np.exp(-np.pi * f * t / Q_0S2) * np.cos(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi))
    else:
        f = SINGLETS_0S2[2]
        x += 0.3 * np.exp(-np.pi * f * t / Q_0S2) * np.cos(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi))
    # Earth tides (12.42 h and 23.93 h), much bigger than the modes
    x += 40 * np.cos(2 * np.pi * t / (12.42 * HOUR)) + 25 * np.cos(2 * np.pi * t / (23.93 * HOUR))
    x += coloured_noise(len(t), rng, noise_sigma)
    return x


def make_network(seed, n=30, split=True, q0=TRUTH["0S0"][1], equal=False):
    rng = np.random.default_rng(seed)
    stations = []
    for k in range(n):
        sig = float(np.exp(rng.normal(0, 0.5)))
        x = make_station(rng, split=split, q0=q0, noise_sigma=sig, equal=equal)
        x = R.highpass(x, DT)
        i5h, n4d = int(5 * HOUR / DT), int(4 * DAY / DT)
        if k == 3:   # 5% of the 4-day window missing -> must be dropped
            x[i5h + 1000:i5h + 1000 + int(0.05 * n4d)] = np.nan
        if k == 7:   # 1% of the 4-day window missing -> kept, zero-filled
            x[i5h + 9000:i5h + 9000 + int(0.01 * n4d)] = np.nan
        if k == 11:  # a glitch inside the window -> must be dropped
            x[i5h + 20000] = 500.0
        stations.append(x)
    return stations


def stack_window(stations, t0, length):
    amps, f, log = [], None, []
    for x in stations:
        ok, y, info = R.quality_check(R.window(x, DT, t0, length))
        log.append(info)
        if not ok:
            continue
        f, a = R.hann_spectrum(y, DT)
        amps.append(R.normalise(f, a))
    return f, np.array(amps), log


# %% [markdown]
# ## Test 1 – frequencies and station rules (4-day window, from 5 h)

# %%
stations = make_network(seed=1)
fA, ampsA, logA = stack_window(stations, 5 * HOUR, 4 * DAY)
stackA = ampsA.mean(axis=0)
dropped = [(k, i["reason"]) for k, i in enumerate(logA) if i["reason"] != "ok"]
print("Dropped stations:", dropped, "| kept:", len(ampsA))

results = {"dropped_4day": dropped}
truth_f = {"0S0": TRUTH["0S0"][0], "0S3": TRUTH["0S3"][0], "0S4": TRUTH["0S4"][0],
           "1S0": TRUTH["1S0"][0], "0S2": SINGLETS_0S2[2]}
t1 = {}
for name, (f_prem, _) in R.PREM.items():
    if name == "0S2":
        f_meas = R.band_centroid(fA, stackA)
    else:
        f_meas, _ = R.peak_near(fA, stackA, f_prem)
    t1[name] = {"measured_uHz": f_meas / UHZ, "planted_uHz": truth_f[name] / UHZ,
                "error_uHz": (f_meas - truth_f[name]) / UHZ,
                "off_PREM_pct": 100 * (f_meas - f_prem) / f_prem}
    print(f"{name}: measured {f_meas/UHZ:9.3f}  planted {truth_f[name]/UHZ:9.3f}  "
          f"error {(f_meas-truth_f[name])/UHZ:+.3f} uHz  vs PREM {t1[name]['off_PREM_pct']:+.3f}%")
results["T1_4day"] = t1

# %% [markdown]
# ## Test 2 – can each window length resolve the planted 5-singlet 0S2?

# %%
def splitting_test(stations, days):
    f, amps, _ = stack_window(stations, 5 * HOUR, days * DAY)
    snr = np.array([R.snr_0s2(f, a) for a in amps])
    good = amps[snr >= 5]
    if len(good) == 0:
        return f, None, [], 0, snr
    stack = good.mean(axis=0)
    peaks, _ = R.resolved_peaks(f, stack)
    return f, stack, peaks, len(good), snr

t2 = {}
curves = {}
for days in [2, 4, 7, 8, 10]:
    f, stack, peaks, ngood, snr = splitting_test(stations, days)
    pf = [p[0] / UHZ for p in peaks]
    width = (max(pf) - min(pf)) if len(pf) >= 4 else None
    t2[days] = {"good_stations": ngood, "n_peaks": len(pf), "peaks_uHz": pf, "width_uHz": width}
    curves[days] = (f, stack)
    print(f"{days:>2} days: good stations {ngood:2d}, resolved peaks {len(pf)} -> "
          + ", ".join(f"{p:.2f}" for p in pf) + (f" | width {width:.2f} uHz" if width else ""))
results["T2_split"] = t2
print("Planted singlets:", np.round(SINGLETS_0S2 / UHZ, 3), "planted width",
      round((SINGLETS_0S2[-1] - SINGLETS_0S2[0]) / UHZ, 3), "| predicted", round(R.PRED_WIDTH / UHZ, 2))

# %% [markdown]
# ## Test 3 – null: 0S2 NOT split. The method must not invent peaks.

# %%
null_counts = []
for seed in range(10, 20):
    st = make_network(seed=seed, split=False)
    _, _, peaks, ngood, _ = splitting_test(st, 8)
    null_counts.append(len(peaks))
print("Null (unsplit) 8-day peak counts over 10 fake networks:", null_counts)
results["T3_null_counts"] = null_counts

split_counts = []
for seed in range(20, 30):
    st = make_network(seed=seed, split=True)
    _, _, peaks, ngood, _ = splitting_test(st, 8)
    split_counts.append(len(peaks))
print("Split 8-day peak counts over 10 fake networks:", split_counts)
results["T2_repeat_counts"] = split_counts

# All five singlets equally strong: can 8 days resolve all five?
eq = make_network(seed=50, equal=True)
for days in [4, 7, 8, 10]:
    _, _, peaks, ngood, _ = splitting_test(eq, days)
    print(f"Equal singlets, {days:>2} days: {len(peaks)} peaks ->", ", ".join(f"{p[0]/UHZ:.2f}" for p in peaks))
    results.setdefault("T2_equal", {})[days] = [p[0] / UHZ for p in peaks]

# %% [markdown]
# ## Test 4 – Q of 0S0 from the decay over 3 weeks (48 h windows every 12 h)

# %%
def q_test(stations, f0, n_boot=1000, seed=0, correct=True):
    starts = np.arange(5 * HOUR, T_TOTAL - 2 * DAY + 1, 12 * HOUR)
    centres = starts + DAY
    per_station = []  # station x window peak heights (normalised by first-window norm)
    for x in stations:
        row = []
        for s in starts:
            ok, y, _ = R.quality_check(R.window(x, DT, s, 2 * DAY))
            if not ok:
                row.append(np.nan); continue
            f, a = R.hann_spectrum(y, DT)
            h = R.peak_near(f, a, f0, frac=0.005)[1]
            row.append(R.noise_corrected_height(f, a, h) if correct else h)
        per_station.append(row)
    P = np.array(per_station)
    P = P[np.all(np.isfinite(P), axis=1)]
    P = P / P[:, :1]
    q = R.q_from_decay(centres, P.mean(axis=0), f0)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        s = P[rng.integers(0, len(P), len(P))]
        boots.append(R.q_from_decay(centres, s.mean(axis=0), f0))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return q, lo, hi, centres, P.mean(axis=0)

t4 = []
for q_true in [5600, 3000]:
    for seed in range(60, 65):
        st = make_network(seed=seed, q0=q_true)
        raw = q_test(st, R.PREM["0S0"][0], n_boot=200, correct=False)[0]
        q, lo, hi, cen, mean_amp = q_test(st, R.PREM["0S0"][0], n_boot=400)
        t4.append({"planted": q_true, "seed": seed, "raw": raw, "Q": q, "lo95": lo, "hi95": hi,
                   "covered": bool(lo <= q_true <= hi)})
        print(f"Planted Q {q_true}: raw {raw:.0f} | noise-corrected {q:.0f} (95% {lo:.0f}-{hi:.0f})"
              f" {'covers' if lo <= q_true <= hi else 'MISSES'}")
results["T4_Q"] = t4

# %% [markdown]
# ## Figure: the 0S2 band at each window length

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
ax = axes[0]
for days, col in zip([2, 4, 8, 10], ["#bbbbbb", "#888888", "#1f6fb2", "#d1495b"]):
    f, s = curves[days]
    sel = (f > 290 * UHZ) & (f < 328 * UHZ)
    ax.plot(f[sel] / UHZ, s[sel] / s[sel].max(), color=col, lw=1.6, label=f"{days}-day window")
for fs in SINGLETS_0S2:
    ax.axvline(fs / UHZ, color="k", ls=":", lw=0.8)
ax.set_xlabel("Frequency (µHz)"); ax.set_ylabel("Stacked amplitude (scaled)")
ax.set_title("Synthetic 0S2: planted singlets (dotted) vs window length")
ax.legend(frameon=False)

ax = axes[1]
sel = (fA > 250 * UHZ) & (fA < 1700 * UHZ)
ax.semilogy(fA[sel] / UHZ, stackA[sel], color="#333333", lw=0.9)
for name, (f0, _) in R.PREM.items():
    ax.axvline(f0 / UHZ, color="#d1495b", lw=0.8, alpha=0.6)
    ax.text(f0 / UHZ + 12, stackA[sel].max() * 0.9, name, rotation=90,
            ha="left", va="top", fontsize=8, color="#d1495b")
ax.set_xlabel("Frequency (µHz)"); ax.set_ylabel("Stacked amplitude")
ax.set_title("Synthetic 4-day stack; red = PREM frequencies")
fig.tight_layout()
fig.savefig(OUT / "synthetic_check.png", dpi=150)

with open(OUT / "synthetic_results.json", "w") as fh:
    json.dump(results, fh, indent=2, default=float)
print("Saved", OUT)
