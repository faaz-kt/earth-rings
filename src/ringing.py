"""Core methods for "The Earth rings like a bell".

Everything here works on plain NumPy arrays, so it runs the same on synthetic
records and on real seismometer data. The rules (thresholds, bands, windows)
follow PLAN.md, which was locked before any real data was seen.
"""
import numpy as np
from scipy.signal import butter, sosfiltfilt

UHZ = 1e-6  # one microhertz, in Hz

# PREM reference frequencies (Hz) and Q, fixed in PLAN.md
PREM = {
    "0S2": (309.28 * UHZ, 510.0),
    "0S3": (468.56 * UHZ, None),
    "0S4": (647.07 * UHZ, None),
    "0S0": (814.31 * UHZ, 5327.0),
    "1S0": (1631.34 * UHZ, None),
}
SPLIT_B = 14.905e-3            # Dahlen & Sailor (1979) rotation term for 0S2
PRED_WIDTH = 4 * SPLIT_B * PREM["0S2"][0]   # f(+2) - f(-2), about 18.44 uHz

BAND_0S2 = (295 * UHZ, 323 * UHZ)
NOISE_0S2 = [(250 * UHZ, 290 * UHZ), (330 * UHZ, 370 * UHZ)]
NORM_BAND = (0.2e-3, 2e-3)


# ---------------------------------------------------------------- cleaning
def highpass(x, dt, fc=0.1e-3, order=4):
    """Remove Earth tides and drift: zero-phase Butterworth high-pass."""
    sos = butter(order, fc, btype="highpass", fs=1.0 / dt, output="sos")
    return sosfiltfilt(sos, x)


def quality_check(x, max_gap_frac=0.02, block=360, local_factor=30.0):
    """Apply the PLAN.md station rules to one window.

    x may contain NaN for missing samples. Returns (ok, cleaned, info):
    - dropped if > 2% missing, if the channel is dead, or if any 1-hour block is
      > 30x louder than the hours around it (a glitch; see local_glitch);
    - otherwise gaps are filled with zeros and the fill fraction is logged.
    """
    missing = ~np.isfinite(x)
    frac = missing.mean()
    info = {"gap_frac": float(frac)}
    if frac > max_gap_frac:
        info["reason"] = "too many gaps"
        return False, None, info
    y = np.where(missing, 0.0, x)
    good = y[~missing]
    y = y - good.mean()
    if np.std(good) == 0:
        info["reason"] = "dead channel"
        return False, None, info
    if local_glitch(y, missing, block, local_factor):
        info["reason"] = "glitch or clipping"
        return False, None, info
    info["reason"] = "ok"
    return True, y, info


def local_glitch(y, missing, block=360, factor=30.0, neigh=6):
    """True if any 1-hour block is far louder than the hours around it.

    Changed 25 Nov 2026 (see PLAN.md, Changes): the first rule compared every
    sample with the whole window's spread, which flagged the earthquake's own
    surface waves. A glitch (spike, step, burst) is sudden; the earthquake's
    signal fades smoothly. So each 1-hour block's RMS is compared with the
    median RMS of the 6 blocks on either side; > 30x means a glitch.
    """
    nb = len(y) // block
    rms = np.full(nb, np.nan)
    for i in range(nb):
        seg, m = y[i * block:(i + 1) * block], missing[i * block:(i + 1) * block]
        if (~m).sum() > block // 2:
            rms[i] = np.sqrt(np.mean(seg[~m] ** 2))
    for i in range(nb):
        if not np.isfinite(rms[i]):
            continue
        nbrs = np.r_[rms[max(0, i - neigh):i], rms[i + 1:i + 1 + neigh]]
        nbrs = nbrs[np.isfinite(nbrs)]
        if len(nbrs) >= 3 and rms[i] > factor * np.median(nbrs):
            return True
    return False


# ---------------------------------------------------------------- spectra
def hann_spectrum(x, dt, pad=8):
    """Hann-tapered, zero-padded amplitude spectrum. Returns (f in Hz, amp)."""
    n = len(x)
    w = np.hanning(n)
    nfft = int(pad * n)
    spec = np.fft.rfft((x - x.mean()) * w, nfft)
    f = np.fft.rfftfreq(nfft, dt)
    return f, np.abs(spec)


def normalise(f, amp, band=NORM_BAND):
    """Divide by the median amplitude in 0.2-2 mHz, so noisy stations don't dominate."""
    sel = (f >= band[0]) & (f <= band[1])
    return amp / np.median(amp[sel])


def band_median(f, amp, bands):
    sel = np.zeros_like(f, dtype=bool)
    for lo, hi in bands:
        sel |= (f >= lo) & (f <= hi)
    return float(np.median(amp[sel]))


def refine_peak(f, amp, i):
    """Parabola through the top 3 points (log amplitude) -> sub-bin frequency."""
    if i <= 0 or i >= len(amp) - 1:
        return f[i], amp[i]
    y0, y1, y2 = np.log(amp[i - 1 : i + 2])
    denom = y0 - 2 * y1 + y2
    d = 0.5 * (y0 - y2) / denom if denom != 0 else 0.0
    df = f[1] - f[0]
    return f[i] + d * df, float(np.exp(y1 - 0.25 * (y0 - y2) * d))


def peak_near(f, amp, f_ref, frac=0.01):
    """Highest peak within +/- frac of a reference frequency (T1)."""
    sel = np.where((f >= f_ref * (1 - frac)) & (f <= f_ref * (1 + frac)))[0]
    i = sel[np.argmax(amp[sel])]
    return refine_peak(f, amp, i)


def band_centroid(f, amp, band=BAND_0S2):
    sel = (f >= band[0]) & (f <= band[1])
    return float(np.sum(f[sel] * amp[sel]) / np.sum(amp[sel]))


def resolved_peaks(f, amp, band=BAND_0S2, noise_bands=NOISE_0S2,
                   min_ratio=3.0, min_sep=2.5 * UHZ, dip=0.8,
                   sidelobe_frac=0.08, sidelobe_reach=12 * UHZ):
    """Count resolved peaks in a band, using the PLAN.md T2 rule.

    A peak counts if it is a local maximum that is (i) >= 3x the noise level,
    (ii) >= 2.5 uHz from any taller counted peak, and (iii) between it and the
    nearest taller counted peak the spectrum dips below 80% of its own height.
    (iv) Added 25 Nov 2026 after run 3 (PLAN.md, Changes): a peak smaller than 8% of
    a taller peak within +/-12 uHz is rejected. The Hann taper's side lobes are at
    most ~2.7% of their main peak, so on very clean signals they passed (i)-(iii).
    Returns a list of (freq, height), sorted by frequency.
    """
    noise = band_median(f, amp, noise_bands)
    idx = np.where((f >= band[0]) & (f <= band[1]))[0]
    a = amp[idx]
    loc = [k for k in range(1, len(a) - 1) if a[k] >= a[k - 1] and a[k] > a[k + 1]]
    loc = [k for k in loc if a[k] >= min_ratio * noise]
    loc.sort(key=lambda k: -a[k])
    kept = []
    for k in loc:
        ok = True
        for j in kept:
            if abs(f[idx[k]] - f[idx[j]]) < min_sep:
                ok = False
                break
        if ok:
            near = np.abs(f[idx] - f[idx[k]]) <= sidelobe_reach
            if a[k] < sidelobe_frac * a[near].max():
                ok = False
        if ok and kept:
            # nearest taller kept peak
            j = min(kept, key=lambda j: abs(j - k))
            lo, hi = sorted((j, k))
            if a[lo:hi + 1].min() >= dip * a[k]:
                ok = False
        if ok:
            kept.append(k)
    out = [refine_peak(f, amp, idx[k]) for k in kept]
    return sorted(out), noise


def snr_0s2(f, amp):
    sel = (f >= BAND_0S2[0]) & (f <= BAND_0S2[1])
    return float(amp[sel].max() / band_median(f, amp, NOISE_0S2))


# ---------------------------------------------------------------- Q
Q_NOISE_0S0 = [(770 * UHZ, 800 * UHZ), (860 * UHZ, 890 * UHZ)]


def noise_corrected_height(f, amp, height, noise_bands=None):
    """Remove the noise floor's contribution from a peak height.

    Noise adds to a peak's amplitude, so late (weak) windows look too strong and
    Q comes out too high. For random noise the mean-square amplitude is
    median^2 / ln 2; subtract it in quadrature.
    """
    bands = noise_bands or Q_NOISE_0S0
    med = band_median(f, amp, bands)
    ms = height ** 2 - med ** 2 / np.log(2)
    return float(np.sqrt(ms)) if ms > 0 else np.nan   # peak buried in noise -> no measurement


def robust_decay(P, min_stations=10):
    """Typical decay curve across stations, robust to a few broken readings.

    P: stations x windows (NaN = no measurement). Changed 25 Nov 2026 (PLAN.md,
    Changes): each station is scaled by its own median, then the median across
    stations is taken per window (a mean let a few broken windows dominate).
    Windows with fewer than min_stations measurements are left out (NaN).
    """
    P = P / np.nanmedian(P, axis=1, keepdims=True)
    n = np.isfinite(P).sum(axis=0)
    with np.errstate(all="ignore"):
        curve = np.nanmedian(np.where(np.isfinite(P), P, np.nan), axis=0)
    curve[n < min_stations] = np.nan
    return curve


def q_from_decay(t_centres, amps, f0):
    """Q from log(amplitude) = const - (pi f0 / Q) t. Returns Q (inf if no decay)."""
    t_centres, amps = np.asarray(t_centres, float), np.asarray(amps, float)
    ok = np.isfinite(amps) & (amps > 0)
    if ok.sum() < 3:
        return np.nan
    slope = np.polyfit(t_centres[ok], np.log(amps[ok]), 1)[0]
    return np.inf if slope >= 0 else -np.pi * f0 / slope


def window(x, dt, t0, length):
    i0 = int(round(t0 / dt))
    return x[i0 : i0 + int(round(length / dt))]
