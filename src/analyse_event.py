# %% [markdown]
# # Run the locked tests T1–T4 on one earthquake
#
# Input: the prepared .npz records from download_data.py. Output: results.json
# (every number the tests use) and spectra.npz (stacks for the figures).
# Rules, windows and thresholds are exactly those in PLAN.md; nothing here is
# tuned on the real data.

# %%
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ringing as R

UHZ, HOUR, DAY = R.UHZ, 3600.0, 86400.0


def load(folder):
    recs = []
    for p in sorted(Path(folder).glob("*.npz")):
        z = np.load(p)
        x = z["x"].astype(float)
        dt = float(z["dt"])
        miss = ~np.isfinite(x)
        y = R.highpass(np.where(miss, 0.0, x), dt)   # tides out; gaps restored below
        y[miss] = np.nan
        recs.append({"name": p.stem, "x": y, "dt": dt, "lat": float(z["lat"]), "lon": float(z["lon"])})
    return recs


def window_spectra(recs, t0, length):
    names, amps, log, f = [], [], {}, None
    for r in recs:
        w = R.window(r["x"], r["dt"], t0, length)
        if len(w) < int(length / r["dt"]):
            log[r["name"]] = "record too short"; continue
        ok, y, info = R.quality_check(w)
        log[r["name"]] = info["reason"] + (f" (filled {info['gap_frac']:.2%})" if ok and info["gap_frac"] else "")
        if not ok:
            continue
        f, a = R.hann_spectrum(y, r["dt"])
        names.append(r["name"]); amps.append(R.normalise(f, a))
    return f, names, np.array(amps), log


def t1_frequencies(f, stack, split_peaks):
    out = {}
    for name, (f_prem, _) in R.PREM.items():
        if name == "0S2":
            if len(split_peaks) == 5:
                fm, how = split_peaks[2][0], "central singlet (8-day stack)"
            else:
                fm, how = R.band_centroid(f, stack), "band centre (4-day stack)"
        else:
            fm, how = R.peak_near(f, stack, f_prem)[0], "peak (4-day stack)"
        out[name] = {"measured_uHz": fm / UHZ, "PREM_uHz": f_prem / UHZ, "method": how,
                     "off_PREM_pct": 100 * (fm - f_prem) / f_prem,
                     "within_0p5pct": bool(abs(fm - f_prem) / f_prem <= 0.005)}
    out["PASS"] = out["0S0"]["within_0p5pct"] and out["0S2"]["within_0p5pct"]
    return out


def t2_splitting(recs, days):
    f, names, amps, log = window_spectra(recs, 5 * HOUR, days * DAY)
    snr = np.array([R.snr_0s2(f, a) for a in amps])
    good = snr >= 5
    res = {"days": days, "stations_used": len(names), "good_signal": [n for n, g in zip(names, good) if g],
           "snr": dict(zip(names, map(float, snr))), "quality_log": log}
    if good.sum() == 0:
        res.update({"n_peaks": 0, "peaks_uHz": [], "status": "untestable"})
        return res, f, None
    stack = amps[good].mean(axis=0)
    peaks, noise = R.resolved_peaks(f, stack)
    per_sta = {n: len(R.resolved_peaks(f, a)[0]) for n, a, g in zip(names, amps, good) if g}
    pf = [p[0] / UHZ for p in peaks]
    res.update({"n_peaks": len(pf), "peaks_uHz": pf, "peak_heights": [p[1] for p in peaks],
                "noise_level": noise, "per_station_peaks": per_sta, "PASS": len(pf) >= 3})
    if len(pf) >= 4:
        w = max(pf) - min(pf)
        res["width_uHz"] = w
        res["width_vs_pred_pct"] = 100 * (w * UHZ - R.PRED_WIDTH) / R.PRED_WIDTH
        res["width_agrees_10pct"] = bool(abs(w * UHZ - R.PRED_WIDTH) / R.PRED_WIDTH <= 0.10)
    elif len(pf) == 3:
        res["width_lower_bound_uHz"] = max(pf) - min(pf)
    return res, f, stack


def t4_q(recs, n_boot=1000, seed=0):
    f0 = R.PREM["0S0"][0]
    dt = recs[0]["dt"]
    total = len(recs[0]["x"]) * dt
    starts = np.arange(5 * HOUR, total - 2 * DAY + 1, 12 * HOUR)
    centres = starts + DAY
    rows = {"corrected": [], "raw": []}
    names = []
    for r in recs:
        rc, rr = [], []
        for s in starts:
            ok, y, _ = R.quality_check(R.window(r["x"], dt, s, 2 * DAY))
            if not ok:
                rc.append(np.nan); rr.append(np.nan); continue
            f, a = R.hann_spectrum(y, dt)
            h = R.peak_near(f, a, f0, frac=0.005)[1]
            rr.append(h); rc.append(R.noise_corrected_height(f, a, h))
        rows["corrected"].append(rc); rows["raw"].append(rr); names.append(r["name"])
    out = {"window_centres_h": (centres / HOUR).tolist()}
    rng = np.random.default_rng(seed)
    for kind, M in rows.items():
        P = np.array(M)
        keep = np.isfinite(P).mean(axis=1) >= 0.5      # station measured in at least half the windows
        P = P[keep]
        curve = R.robust_decay(P)
        q = R.q_from_decay(centres, curve, f0)
        boots = [R.q_from_decay(centres, R.robust_decay(P[rng.integers(0, len(P), len(P))]), f0)
                 for _ in range(n_boot)]
        lo, hi = np.nanpercentile(boots, [2.5, 97.5])
        out[kind] = {"Q": q, "lo95": lo, "hi95": hi, "stations": int(keep.sum()),
                     "mean_decay": curve.tolist()}
    c = out["corrected"]
    out["consistent_with_PREM_5327"] = bool(c["lo95"] <= 5327 <= c["hi95"])
    return out


def main(folder, outdir):
    recs = load(folder)
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    print(f"{len(recs)} station records loaded")
    fA, namesA, ampsA, logA = window_spectra(recs, 5 * HOUR, 4 * DAY)
    stackA = ampsA.mean(axis=0)
    split, stacks, fs = {}, {}, {}
    for d in (7, 8, 10):
        split[d], fs[d], stacks[d] = t2_splitting(recs, d)
    peaks8 = [(p * UHZ,) for p in split[8]["peaks_uHz"]]
    results = {
        "n_records": len(recs),
        "window_A": {"stations_used": len(namesA), "quality_log": logA},
        "T1": t1_frequencies(fA, stackA, peaks8),
        "T2_T3": split,
        "T4": t4_q(recs),
    }
    with open(outdir / "results.json", "w") as fh:
        json.dump(results, fh, indent=1, default=float)
    # compact outputs for figures and audio (cropped, float32)
    cA = (fA >= 150 * UHZ) & (fA <= 2000 * UHZ)
    band = lambda f: (f >= 280 * UHZ) & (f <= 340 * UHZ)
    cB = band(fs[8])
    good8 = split[8]["good_signal"]
    best = max(split[8]["snr"], key=split[8]["snr"].get) if split[8]["snr"] else recs[0]["name"]
    _, n8, a8, _ = window_spectra([r for r in recs if r["name"] in good8], 5 * HOUR, 8 * DAY)
    rec = next(r for r in recs if r["name"] == best)
    np.savez_compressed(
        outdir / "media_inputs.npz",
        fA=fA[cA].astype(np.float32), stackA=stackA[cA].astype(np.float32),
        **{f"f{d}": fs[d][band(fs[d])].astype(np.float32) for d in stacks if stacks[d] is not None},
        **{f"stack{d}": stacks[d][band(fs[d])].astype(np.float32) for d in stacks if stacks[d] is not None},
        good8_names=np.array(n8), good8_spectra=(a8[:, cB] if len(a8) else np.zeros((0, cB.sum()))).astype(np.float32),
        audio_station=best, audio_x=np.nan_to_num(rec["x"]).astype(np.float32), dt=rec["dt"],
        lat=np.array([r["lat"] for r in recs]), lon=np.array([r["lon"] for r in recs]),
        names=np.array([r["name"] for r in recs]))
    t1, s8, q = results["T1"], split[8], results["T4"]["corrected"]
    print("T1:", {k: round(v["off_PREM_pct"], 3) for k, v in t1.items() if k != "PASS"}, "PASS" if t1["PASS"] else "FAIL")
    print("T2 (8 d):", s8["n_peaks"], "peaks", [round(p, 2) for p in s8["peaks_uHz"]],
          "| good stations", len(s8["good_signal"]))
    print("T3 width:", s8.get("width_uHz"), "| T4 Q:", f"{q['Q']:.0f} ({q['lo95']:.0f}-{q['hi95']:.0f})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("prepared")
    ap.add_argument("outdir")
    a = ap.parse_args()
    main(a.prepared, a.outdir)
