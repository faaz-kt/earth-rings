# Plan: The Earth rings like a bell

**Drafted and LOCKED 25 November 2026, ~17:00 IST, before any real seismometer data was downloaded or looked
at.** Faaz asked for the plan to be locked now. Anything changed after locking goes in "Changes" at the bottom,
with the date and the reason. Results that come out "wrong" are reported exactly like results that come out "right".

## What we are testing

After a giant earthquake the whole Earth vibrates in its free oscillations (normal modes) for days to weeks.
Each mode has a frequency fixed by the Earth's inside (how stiff and dense each layer is). PREM, the standard
reference model of the Earth (Dziewonski & Anderson 1981), predicts those frequencies. We measure them from open
seismometer records and check the prediction.

## Faaz's prediction (25 Nov 2026, before any data; from his project spec)

1. The measured frequencies of **0S0** (the "breathing" mode, ~20.5 min) and **0S2** (the "football" mode,
   ~54 min) are each **within 0.5% of PREM**.
2. **0S2 shows at least 3 resolvable split peaks** at stations with good signal, because the Earth's rotation and
   its slight flattening split 0S2 into 5 separate singlets.

The exact tests, thresholds and the extra comparisons (splitting width, Q of 0S0) were written by Claude from that
spec and are fixed here.

## Reference numbers (fixed now)

PREM frequencies (µHz), from the PREM column of G. Masters' normal-mode lecture notes (UCSD SIO224, Table 1):

| Mode | PREM frequency (µHz) | Period | PREM Q |
|---|---|---|---|
| 0S2 | 309.28 | 53.9 min | 510 |
| 0S3 | 468.56 | 35.6 min | (reported only) |
| 0S4 | 647.07 | 25.8 min | (reported only) |
| 0S0 | 814.31 | 20.5 min | 5327 |
| 1S0 | 1631.34 | 10.2 min | (reported only) |

**0S2 splitting prediction:** first-order splitting of a singlet m is f_m = f0 (1 + a + b·m + c·m²), with the
rotation and ellipticity splitting parameters of Dahlen & Sailor (1979) for 0S2: b = 14.905 × 10⁻³,
c = −0.267 × 10⁻³ (as quoted by Häfner & Widmer-Schnidrig 2013, GJI 192, 285). The full width, f(+2) − f(−2) = 4·b·f0,
does not depend on a or c. With f0 = 309.28 µHz: **predicted splitting width = 18.44 µHz**, singlets about
4.6 µHz apart.

## Data (fixed now)

- **Main event:** 2011 Tohoku-oki, M9.1, origin 2011-03-11 05:46:24 UTC.
- **Replications (same code, no changes):** 2004 Sumatra–Andaman M9.1 (2004-12-26 00:58:53 UTC) and 2010 Maule,
  Chile M8.8 (2010-02-27 06:34:11 UTC).
- **Records:** vertical long-period channel **LHZ** (1 sample per second) from the IRIS/EarthScope FDSN service,
  networks **IU and II** (the Global Seismographic Network). Location code: 00 if present, else 10. Download from
  origin to origin + 21 days.
- **Processing, the same for every station:** remove instrument response to acceleration (pre-filter corners
  0.05–0.1 mHz and 10–20 mHz), decimate to one sample per 10 s, remove mean and linear trend, high-pass above
  0.1 mHz to remove Earth tides.
- **Station quality rules (applied before any spectrum is looked at):** a station is dropped for a window if more
  than 2% of the window is missing, or if any sample exceeds 20× the window's robust spread (median absolute
  deviation), which flags glitches and clipping. Short gaps (≤ 2%) are filled with zeros, and the fill is logged.
  No station is removed by hand.

## Windows and spectra (fixed now)

- All windows start **5 hours after origin** (after the big surface waves have passed several times).
- **Window A, 4 days (96 h):** frequencies of 0S0, 0S2 (centre), 0S3, 0S4, 1S0. (Faaz's spec asked for ≥ 48 h.)
- **Window B, 8 days (192 h), primary for splitting**; 7 and 10 days are reported as checks.
- **Q of 0S0:** 48-hour windows starting every 12 hours, from 5 h to day 21.
- Spectrum: Hann taper, zero-padded to 8× length, amplitude spectrum. Station spectra are normalised by their
  median amplitude in 0.2–2 mHz and then averaged (stacked). Peak frequency: highest point of the stack, refined
  with a parabola through the top 3 points (on log amplitude).

## Tests

**T1, frequencies (Faaz's prediction 1).** In the Window A stack, find the highest peak within ±1% of each PREM
frequency. 0S0 frequency: that peak. 0S2 frequency: the central (m = 0) singlet in the Window B stack if T2
finds 5 peaks; otherwise the amplitude-weighted centre of the 0S2 band (295–323 µHz) in the Window A stack.
**Pass** if both 0S0 and 0S2 are within 0.5% of PREM. 0S3, 0S4 and 1S0 are reported with the same 0.5%
yardstick but do not decide the test.

**T2, splitting (Faaz's prediction 2).** "Good signal" stations: in Window B, 0S2 band peak ≥ 5× the median
amplitude in 250–290 µHz and 330–370 µHz. In the stack of good-signal stations, a **resolved peak** in
295–323 µHz is a local maximum that (i) is at least 3× that same noise level, (ii) is at least 2.5 µHz from any
taller counted peak, and (iii) has a dip to its taller neighbour that goes below 80% of its own height.
**Pass** if the good-signal stack shows **at least 3 resolved peaks**. The count at each good-signal station is
also reported. If no station is "good signal", T2 is reported as untestable, not failed.

**T3, splitting width (comparison, reported).** If 4–5 peaks are resolved, width = highest minus lowest
resolved peak; compared with the predicted 18.44 µHz. **Agrees** if within 10%. If only 3 peaks are found, the
width is reported as a lower bound and not judged.

**T4, Q of 0S0 (comparison, reported).** The 0S0 peak amplitude in each 48 h window falls as exp(−π f t / Q).
Q comes from a straight-line fit of log(amplitude) against window centre time, using the stack; a 95% interval
comes from resampling stations (bootstrap, 1000 draws). **Consistent with PREM** if the interval contains 5327.

**Replications:** T1–T4 re-run unchanged on Sumatra 2004 and Chile 2010.

## Order

1. Build the pipeline and test it on synthetic records with planted modes, including a planted 5-singlet 0S2 and a
   planted 0S0 Q, and a "null" synthetic where 0S2 is not split (the method must not invent peaks).
2. Download Tohoku data; apply the quality rules; run T1–T4 **once**.
3. Run the replications.
4. Report every result, whichever way it comes out.

## Weak points known before seeing results

- Vertical seismometers record 0S2 weakly; at many stations it may be buried in noise. Gravimeters would do
  better (left out: IGETS needs registration).
- The splitting parameters come from first-order theory for a model close to PREM, not from PREM itself; the
  real Earth adds small extra splitting from 3-D structure.
- 0S0's Q is very high (~5300): its amplitude falls only by about a third over 3 weeks, so Q will be imprecise.
- Large aftershocks restart some ringing; they are not removed.
- Which singlets a station sees depends on its position relative to the earthquake, so the stack mixes stations
  that see different subsets.
- Neighbouring stations are not independent; the bootstrap intervals are somewhat optimistic.

## Changes

- 25 Nov 2026, ~17:00 IST: **plan locked.** A copy is kept in the "Fill that resume" Claude Project
  (claude/PLAN_earth_rings_locked.md), and its SHA-256 fingerprint is recorded in the repo README, so any later
  edit to the locked text can be detected. Everything below this line is a change made after locking.
- 25 Nov 2026, ~17:30 IST, after the synthetic test, **still no real data seen**: T4 peak heights are
  noise-corrected before the fit (height² minus the noise floor's mean square, noise taken from 770–800 and
  860–890 µHz). Reason: on synthetic records noise inflated late-window heights and pushed Q about 3–8% too high
  (planted 5600 → raw 5543–5992); with the correction the 95% interval contained the planted Q in 10 of 10 fake
  networks (planted Q 5600 and 3000). The uncorrected Q will also be reported.
- Same time, note (no rule changed): in the synthetic, the central 0S2 singlet (m = 0) was weakly excited by the
  simple toy excitation model used (Tohoku epicentre, no fault mechanism), so 4 of 5 singlets were resolved; with all five equally strong, 7–10 day windows
  resolved all five. On real data the T1 rule for 0S2 therefore most likely falls back to the band centre.
- 25 Nov 2026, ~18:05 IST, **after the first real Tohoku run**: that run (17:55 IST) is kept and reported as
  run 1. Its station-quality rule dropped 88 of 101 stations as "glitch or clipping", so T1–T4 ran on only 7
  stations (T1 0S0 +0.59%, 0S2 +0.24% → FAIL; T2 no good-signal station; T4 Q not measurable). Cause: the rule
  compared every sample with the whole window's spread, and the earthquake's own surface waves, still circling
  the Earth 5–10 h after the quake, are far larger than the later ringing; the first synthetic had no surface
  waves, so it missed this. **Rule changed** to what it was meant to catch: a station-window is dropped if any
  1-hour block is more than 30× louder (RMS) than the median of the 6 hours on either side (spikes, steps,
  bursts), or if the channel is dead. Threshold and block length were chosen on a new synthetic test only
  (src/synthetic_quality_test.py: planted surface-wave trains + spike, step and burst glitches; old rule kept
  0/27 clean stations, as on real data; new rule kept 27/27 and dropped 3/3 glitches; T1–T4 correct). No other
  rule, window or threshold changed. T1–T4 are then re-run once with the new rule (run 2), and run 2 is the
  result. Both runs are reported.
- Same time, text correction (no rule changed): "Weak points" says 0S0's amplitude falls "only by about a third
  over 3 weeks"; with Q = 5327 it falls to about half over 3 weeks.
- 25 Nov 2026, ~18:20 IST, **after real run 2**: T1–T3 of run 2 are final (T1 PASS, T2 PASS with 4 singlets,
  T3 width agrees). T4 failed to give a number (Q = infinity): the mean decay curve was dominated by a few broken
  station-windows (one station's late reading was ~68,000× its first; the noise correction also floored buried
  peaks to ~1e-15, which then became a near-zero divisor). **T4 method changed**, chosen without looking at any
  new Q value: a window whose 0S0 peak is buried in noise gives no measurement (not a floor); each station is
  scaled by its own median; the decay curve is the **median** across stations per window (≥ 10 stations);
  stations measured in < 50% of windows are left out; the bootstrap is unchanged. Checked on synthetic only
  (src/synthetic_quality_test.py, 40 stations with surface waves, two late smooth junk bursts and one very
  noisy station): new Q 5654 for planted 5600 and 2994 for planted 3000 (old mean method: 5762 and 2955; the
  planted junk did not reproduce the real blow-up, so this test shows accuracy, not the failure). T4 is re-run
  once (run 3). T1–T3 are unchanged by this and are re-computed identically in run 3.
- 25 Nov 2026, ~18:40 IST, **reporting corrections after run 3 (no test rule changed):**
  1. **0S2 frequency for T1.** The locked fallback ("amplitude-weighted centre of the 295–323 µHz band of the
     4-day stack") gave 309.279 µHz. That is a real measurement, not the band midpoint (309.0) and not PREM, but
     it moves by ~0.05 µHz when the band edges move (293–325: 309.226; 297–321: 309.282), so its near-perfect match
     to PREM is partly luck. Faaz asked (17:43) for a stated measured centre: the **mean of the four resolved
     singlets** (300.02, 304.62, 313.86, 318.43 → 309.23 µHz, −0.016% from PREM) is reported as the headline 0S2
     number, with the centroid beside it. T1 passes with either.
  2. **The PREM reference for 0S0 in the table above is wrong.** 814.31 µHz was read from a garbled scan of a
     lecture-notes table. PREM's 0S0 is 814.664 µHz (0.8146639 mHz, PREM row of the comparison table in the
     Earth, Planets and Space study of 0S0 after Sumatra 2004, 13 gravimeters). The measured 814.647 µHz is
     +0.041% from the locked value and −0.002% from the correct one; T1 passes either way. Both are reported.
     Other PREM values were not affected (0S2 309.28 µHz matches PREM's 3233 s period).
  3. **The m = 0 singlet of 0S2 is missing** (4 of 5 resolved). Likely reason: how strongly an earthquake excites
     each singlet depends on where it sits relative to the rotation axis and on its fault geometry. For the m = 0
     singlet the location factor is proportional to 3cos²θ − 1, which is close to zero at Tohoku's colatitude
     (θ ≈ 52°: 3 × 0.38 − 1 ≈ 0.15, against up to 2), so m = 0 is weakly excited. The synthetic test, with the same
     geometry, also lost m = 0 for this reason. Not proven for the real source (fault mechanism not modelled).
- 25 Nov 2026, ~18:55 IST, **exploratory checks after an outside review (none of these is a pre-registered test):**
  - Missing m = 0 singlet, geometry. At the Tohoku epicentre |Y₂⁰| = 0.048 against |Y₂¹| = 0.376 and |Y₂²| = 0.238,
    so through the source terms that act via the pattern itself (Mrr, Mθθ + Mφφ) m = 0 is ~8× weaker. But the
    angular derivative |∂Y₂⁰/∂θ| = 0.92 is the largest of the three, and a shallow-dipping thrust excites mostly
    through that (Mrθ, Mrφ) term; that term is suppressed only if the mode's shear-traction eigenfunction is
    small at ~20 km depth (plausible because of the free surface, not shown here). The 34 good-signal stations
    are not blind to m = 0 (mean |Y₂⁰| 0.21 against 0.23–0.31). Conclusion: the node explanation is supported for
    part of the source but **not proven**; a full excitation calculation (PREM eigenfunctions, Tohoku CMT, our 34
    stations, rotation + ellipticity) is future work. Item 3 above is therefore weakened from "likely reason" to
    "possible reason".
  - Q of 0S0 vs the span of days fitted (same decay curve): all 38 windows 5766; to day 10: 5574; to day 15: 5920;
    from day 3: 5782; days 5–20: 5826 (raw, uncorrected heights: 5638–5995). Q moves by about ±3% with the span
    and stays above the most precise gravimeter values (5455 ± 17, 5506 ± 19) except over the first 10 days. A
    longer record (30+ days) and a barometric-pressure correction are future work.
- 25 Nov 2026, ~19:35 IST, **third rule change, after run 3 (post-hoc deviation):** the automated test suite
  (PR #2) found that the T2 peak picker counts Hann side lobes (≤ ~2.7% of the main peak) as extra peaks on very
  clean signals: a single clean synthetic peak gave 3 "singlets". **T2 rule (iv) added:** a candidate peak smaller
  than 8% of a taller peak within ±12 µHz is rejected. 8% (not 5%) because noise lifted one side lobe to 5.2% in
  the first synthetic check. Checked on synthetics only: 0 of 180 very clean single-peak records gave extra peaks
  (old rule: extra peaks); split fakes still give 4 (5 when the singlets are equally strong); earlier tests
  unchanged. **Run 4 (Tohoku, all tests, new rule): identical to run 3** (T2 the same 4 singlets 300.02, 304.62,
  313.86, 318.43 µHz; T2 still passes). The replications below were run with this final code only.
- Same time, exploratory taper check (src/taper_check.py, results/tohoku2011/taper_check.json): the 34
  good-signal stations re-stacked with a Blackman–Harris taper (side lobes ~92 dB down, against Hann's ~31 dB)
  give, at 10 days, the same 4 singlets within 0.03 µHz (300.02, 304.65, 313.86, 318.40). At 8 days its wider
  peaks lose m = +2; at 14 days only 23 stations pass and 0S2 has faded, leaving 2. A 4-taper multitaper merges
  neighbours at 8–14 days (its peaks are wider by design), as it did on synthetic data. Conclusion: the singlets
  are not side lobes.
- ~19:35 IST, **replications** (same code, run once each, final rules):
  - **Sumatra 2004** (76 records): T1 pass (0S0 814.661 µHz, −0.000% from PREM 814.664 [+0.043% from the locked
    814.31]; 0S2 band centre −0.023%). T2 pass, 4 singlets at 299.97, **309.25 (m = 0)**, 313.77, 318.44 µHz from 33
    stations; m = −1 is visible but just under the 3× noise rule. T3 18.46 µHz (+0.1%). T4 Q = 5634 (95% 5522–5804),
    not consistent with PREM.
  - **Maule, Chile 2010** (96 records): T1 pass (0S0 814.655 µHz; 0S2 band centre −0.10%). T2 pass, 4 singlets at
    299.90, 304.59, 313.84, 318.30 µHz from 17 stations; m = 0 missing. T3 18.40 µHz (−0.2%). T4 Q = 5765 (95%
    5582–5948), not consistent with PREM.
  - The m = 0 singlet is missing for the two sources near the m = 0 nodal latitude (Tohoku 38.3° N, Maule 35.9° S)
    and present for the one far from it (Sumatra 3.3° N). That supports the geometry explanation (still not a
    full excitation calculation).
