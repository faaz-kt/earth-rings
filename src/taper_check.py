# %% [markdown]
# # Taper check: are the 0S2 singlets real, or side lobes of the Hann taper?
#
# Exploratory check added 25 Nov 2026 (PLAN.md, Changes). The 0S2 stack is
# recomputed with two very different tapers:
# - Blackman-Harris: side lobes ~92 dB down (Hann: ~31 dB), wider main peak;
# - multitaper: the average of 4 orthogonal "Slepian" tapers (time-bandwidth 2.5).
# A real singlet stays at the same frequency whatever the taper; a side lobe moves
# or vanishes. Same stations (the T2 good-signal list), same start time (5 h).

# %%
import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal.windows import blackmanharris, dpss

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ringing as R
import analyse_event as A

UHZ, HOUR, DAY = R.UHZ, 3600.0, 86400.0


def spectrum(y, dt, kind, pad=8):
    n = len(y)
    nfft = pad * n
    f = np.fft.rfftfreq(nfft, dt)
    y = y - y.mean()
    if kind == "hann":
        return f, np.abs(np.fft.rfft(y * np.hanning(n), nfft))
    if kind == "blackmanharris":
        return f, np.abs(np.fft.rfft(y * blackmanharris(n), nfft))
    if kind == "multitaper":
        tapers = dpss(n, 2.5, 4)
        power = np.mean([np.abs(np.fft.rfft(y * w, nfft)) ** 2 for w in tapers], axis=0)
        return f, np.sqrt(power)
    raise ValueError(kind)


def stack(recs, names, days, kind):
    amps, f = [], None
    for r in recs:
        if r["name"] not in names:
            continue
        ok, y, _ = R.quality_check(R.window(r["x"], r["dt"], 5 * HOUR, days * DAY))
        if not ok:
            continue
        f, a = spectrum(y, r["dt"], kind)
        amps.append(R.normalise(f, a))
    return f, np.mean(amps, axis=0), len(amps)


if __name__ == "__main__":
    prepared, results = sys.argv[1], Path(sys.argv[2])
    recs = A.load(prepared)
    good = set(json.load(open(results / "results.json"))["T2_T3"]["8"]["good_signal"])
    out = {}
    for kind in ("hann", "blackmanharris", "multitaper"):
        for days in (8, 10, 14):
            f, s, n = stack(recs, good, days, kind)
            pk = [round(p[0] / UHZ, 2) for p in R.resolved_peaks(f, s)[0]]
            out[f"{kind}_{days}d"] = {"stations": n, "peaks_uHz": pk}
            print(f"{kind:15s} {days:2d} d ({n} st): {pk}")
    json.dump(out, open(results / "taper_check.json", "w"), indent=1)
