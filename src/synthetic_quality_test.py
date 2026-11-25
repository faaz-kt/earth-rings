# %% [markdown]
# # Synthetic test 2: station-quality rule with realistic early surface waves
#
# Added 25 Nov 2026 after the first real run (see PLAN.md, Changes). Real records
# 5-10 h after a giant quake still carry huge surface-wave trains (R3, R4, ...)
# circling the planet. The first glitch rule (any sample > 20x the window's MAD)
# threw out 88 of 101 real stations because of them. This test plants those wave
# trains plus three kinds of real glitch, and checks: (1) the old rule fails as it
# did on real data, (2) the new local rule keeps the clean stations and drops the
# glitchy ones, (3) the full T1-T4 results still come out right.

# %%
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ringing as R

# reuse the generator section of synthetic_test.py (everything before Test 1)
src = (HERE / "synthetic_test.py").read_text().split("# %% [markdown]\n# ## Test 1")[0]
G = {"__file__": str(HERE / "synthetic_test.py")}
exec(src, G)
DT, HOUR, DAY, t = G["DT"], G["HOUR"], G["DAY"], G["t"]


def surface_waves(rng, peak=300.0, tau=10 * HOUR):
    """Wave trains every ~3 h (R1, R2, ...), broadband 5-25 mHz, fading with time."""
    x = np.zeros_like(t)
    for n in range(1, 40):
        tn = n * 3.0 * HOUR + rng.normal(0, 0.3 * HOUR)
        env = np.exp(-0.5 * ((t - tn) / (0.4 * HOUR)) ** 2)
        a = peak * np.exp(-tn / tau)
        f = rng.uniform(5e-3, 25e-3, 6)
        x += a * env * sum(np.cos(2 * np.pi * fi * t + rng.uniform(0, 6.3)) for fi in f) / 2.5
    coda = rng.standard_normal(len(t)) * 0.2 * peak * np.exp(-t / tau)
    return x + coda


def network(seed, glitches=True):
    rng = np.random.default_rng(seed)
    out, truth = [], []
    for k in range(30):
        sig = float(np.exp(rng.normal(0, 0.5)))
        x = G["make_station"](rng, noise_sigma=sig) + surface_waves(rng)
        bad = None
        i0 = int(5 * HOUR / DT) + int(rng.integers(2000, 30000))
        if glitches and k == 2:          # spike
            x[i0] += 3000.0; bad = "spike"
        if glitches and k == 5:          # step (sensor jump)
            x[i0:] += 400.0; bad = "step"
        if glitches and k == 9:          # 10-minute burst of junk
            x[i0:i0 + 60] += 800 * rng.standard_normal(60); bad = "burst"
        out.append(R.highpass(x, DT)); truth.append(bad)
    return out, truth


def old_rule(w):
    m = ~np.isfinite(w); y = np.where(m, 0, w); g = y[~m]
    mad = np.median(np.abs(g - np.median(g))) * 1.4826
    return not (np.max(np.abs(g - g.mean())) > 20 * mad)


# %%
net, truth = network(7)
w = [R.window(x, DT, 5 * HOUR, 4 * DAY) for x in net]
old_keep = [old_rule(v) for v in w]
new_keep = [R.quality_check(v)[0] for v in w]
clean = [b is None for b in truth]
print(f"OLD rule keeps {sum(k and c for k, c in zip(old_keep, clean))}/{sum(clean)} clean stations, "
      f"drops {sum((not k) and (not c) for k, c in zip(old_keep, clean))}/3 glitchy")
print(f"NEW rule keeps {sum(k and c for k, c in zip(new_keep, clean))}/{sum(clean)} clean stations, "
      f"drops {sum((not k) and (not c) for k, c in zip(new_keep, clean))}/3 glitchy "
      f"({[b for b, k in zip(truth, new_keep) if b and not k]})")

# the same check over all windows used later (8-day, 10-day, every 48 h Q window)
for L in (8 * DAY, 10 * DAY):
    kk = [R.quality_check(R.window(x, DT, 5 * HOUR, L))[0] for x in net]
    print(f"  {L/DAY:.0f}-day window: kept {sum(k and c for k, c in zip(kk, clean))}/{sum(clean)} clean, "
          f"dropped {sum((not k) and (not c) for k, c in zip(kk, clean))}/3 glitchy")
starts = np.arange(5 * HOUR, 19 * DAY + 1, 12 * HOUR)
kept_q = np.mean([[R.quality_check(R.window(x, DT, s, 2 * DAY))[0] for s in starts]
                  for x, c in zip(net, clean) if c])
print(f"  48-h Q windows: {kept_q:.1%} of clean station-windows kept")

# %% full pipeline on the harder synthetic (glitch-free stations + glitches), as on real data
import tempfile, subprocess, json
d = Path(tempfile.mkdtemp())
for k, x in enumerate(net):
    np.savez_compressed(d / f"XX.S{k:02d}.00.npz", x=x.astype(np.float32), dt=DT, lat=0.0, lon=0.0)
r = subprocess.run([sys.executable, str(HERE / "analyse_event.py"), str(d), str(d / "out")],
                   capture_output=True, text=True)
print(r.stdout[-800:], r.stderr[-800:])

# %% [markdown]
# ## Q of 0S0 when a few station-windows are broken
# Added 25 Nov 2026 after real run 2: the mean over stations let a few broken
# readings make Q infinite. Plant such readings and compare old (mean) vs new (median).

# %%
def q_rows(stations, f0=R.PREM["0S0"][0]):
    starts = np.arange(5 * HOUR, 21 * DAY - 2 * DAY + 1, 12 * HOUR)
    M = []
    for x in stations:
        row = []
        for s0 in starts:
            ok, y, _ = R.quality_check(R.window(x, DT, s0, 2 * DAY))
            if not ok:
                row.append(np.nan); continue
            f, a = R.hann_spectrum(y, DT)
            row.append(R.noise_corrected_height(f, a, R.peak_near(f, a, f0, frac=0.005)[1]))
        M.append(row)
    return starts + DAY, np.array(M)


def q_old(cen, P, f0=R.PREM["0S0"][0]):
    P = np.where(np.isfinite(P), P, 1e-15)          # old code floored buried peaks at ~1e-15
    P = P[np.all(np.isfinite(P), axis=1)]
    return R.q_from_decay(cen, (P / P[:, :1]).mean(axis=0), f0)


for q_true in (5600, 3000):
    rng = np.random.default_rng(int(q_true))
    sts = []
    for k in range(40):
        x = G["make_station"](rng, q0=q_true, noise_sigma=float(np.exp(rng.normal(0, 0.5)))) + surface_waves(rng)
        if k in (1, 2):   # a smooth 8-hour burst of junk late in the record (slips past the glitch rule)
            c0 = rng.uniform(12, 18) * DAY
            x += 60 * np.exp(-0.5 * ((t - c0) / (3 * HOUR)) ** 2) * rng.standard_normal(len(t))
        if k == 3:        # a very noisy station: 0S0 buried in some windows
            x += 25 * rng.standard_normal(len(t))
        sts.append(R.highpass(x, DT))
    cen, P = q_rows(sts)
    keep = np.isfinite(P).mean(axis=1) >= 0.5
    print(f"planted Q {q_true}: OLD (mean) Q = {q_old(cen, P):.0f} | NEW (median) Q = "
          f"{R.q_from_decay(cen, R.robust_decay(P[keep]), R.PREM['0S0'][0]):.0f}")
