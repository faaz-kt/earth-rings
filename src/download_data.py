# %% [markdown]
# # Download and prepare long-period seismometer records (run in Colab)
#
# For one earthquake: every IU and II station with an LHZ channel, origin to
# origin + 21 days, from the IRIS/EarthScope FDSN service. Each record is
# corrected to ground acceleration, decimated to one sample per 10 s and saved
# as a small .npz file. Raw miniSEED is kept too. Rules follow PLAN.md.

# %%
import argparse
import json
from pathlib import Path

import numpy as np
from obspy import UTCDateTime, Stream
from obspy.clients.fdsn import Client

EVENTS = {
    "tohoku2011": ("2011-03-11T05:46:24", "Tohoku-oki M9.1"),
    "sumatra2004": ("2004-12-26T00:58:53", "Sumatra-Andaman M9.1"),
    "chile2010": ("2010-02-27T06:34:11", "Maule, Chile M8.8"),
}
DAYS = 21
PRE_FILT = (0.05e-3, 0.1e-3, 10e-3, 20e-3)
DT_OUT = 10.0


def pick_location(inv_sta):
    locs = {ch.location_code for ch in inv_sta.channels if ch.code == "LHZ"}
    for loc in ("00", "10"):
        if loc in locs:
            return loc
    return None


def fetch(client, net, sta, loc, t0, t1):
    st = Stream()
    for k in range(0, DAYS, 7):            # 7-day pieces are more reliable
        a, b = t0 + k * 86400, min(t0 + (k + 7) * 86400, t1)
        try:
            st += client.get_waveforms(net, sta, loc, "LHZ", a, b)
        except Exception as e:             # no data for that piece
            print(f"  {net}.{sta}: no data {a.date}-{b.date} ({type(e).__name__})")
    return st


def prepare(st, inv, t0):
    """Response-corrected acceleration on a 10 s grid from origin; NaN where missing."""
    n = int(DAYS * 86400 / DT_OUT)
    out = np.full(n, np.nan)
    st.merge(method=1)
    for tr in st.split():                  # each continuous piece on its own
        if tr.stats.npts < 4 * 3600:       # pieces shorter than 4 h can't be corrected at these periods
            continue
        tr.detrend("linear")
        tr.taper(0.05, max_length=1800)
        tr.remove_response(inventory=inv, output="ACC", pre_filt=PRE_FILT, zero_mean=True, taper=False)
        tr.filter("lowpass", freq=0.04, corners=8, zerophase=True)
        tr.interpolate(sampling_rate=1 / DT_OUT, starttime=tr.stats.starttime
                       + (DT_OUT - (tr.stats.starttime - t0) % DT_OUT) % DT_OUT)
        i0 = int(round((tr.stats.starttime - t0) / DT_OUT))
        d = tr.data.astype(float)
        j0, j1 = max(i0, 0), min(i0 + len(d), n)
        if j1 > j0:
            out[j0:j1] = d[j0 - i0:j1 - i0]
    return out


def main(event, outdir):
    origin, label = EVENTS[event]
    t0 = UTCDateTime(origin)
    t1 = t0 + DAYS * 86400
    out = Path(outdir) / event
    (out / "raw").mkdir(parents=True, exist_ok=True)
    (out / "prepared").mkdir(parents=True, exist_ok=True)
    client = Client("IRIS", timeout=600)
    inv = client.get_stations(network="IU,II", channel="LHZ", starttime=t0, endtime=t1, level="response")
    log = []
    for net in inv:
        for sta in net:
            loc = pick_location(sta)
            name = f"{net.code}.{sta.code}.{loc}"
            dst = out / "prepared" / f"{name}.npz"
            if loc is None or dst.exists():
                continue
            st = fetch(client, net.code, sta.code, loc, t0, t1)
            if len(st) == 0:
                log.append({"station": name, "status": "no data"}); continue
            try:   # raw copy; some records can't be Steim-compressed, so fall back to plain floats
                st.write(str(out / "raw" / f"{name}.mseed"), format="MSEED")
            except Exception:
                for tr in st:
                    tr.data = tr.data.astype("float64")
                st.write(str(out / "raw" / f"{name}.mseed"), format="MSEED", encoding="FLOAT64")
            try:
                x = prepare(st, inv, t0)
            except Exception as e:
                log.append({"station": name, "status": f"prep failed: {e}"}); continue
            np.savez_compressed(dst, x=x.astype(np.float32), dt=DT_OUT, lat=sta.latitude, lon=sta.longitude)
            cover = float(np.isfinite(x).mean())
            log.append({"station": name, "status": "ok", "coverage": cover})
            print(f"{name}: coverage {cover:.1%}")
    with open(out / "download_log.json", "w") as fh:
        json.dump({"event": event, "label": label, "origin": origin, "stations": log}, fh, indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("event", choices=EVENTS)
    ap.add_argument("--out", default="/content/drive/MyDrive/bigdata/earth-rings")
    a = ap.parse_args()
    main(a.event, a.out)
