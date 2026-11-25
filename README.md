# The Earth rings like a bell

[![Tests](https://github.com/faaz-kt/earth-rings/actions/workflows/tests.yml/badge.svg)](https://github.com/faaz-kt/earth-rings/actions/workflows/tests.yml)

![The Earth rings like a bell: stacked spectrum, split football mode, decay of the breathing mode](media/tohoku/hero.png)

After a giant earthquake the whole planet vibrates for weeks, like a struck bell. Each way of vibrating (a *normal
mode*) has a pitch set by what the Earth is made of. Using only open seismometer data from the 2011 Tohoku M9.1
earthquake, this project picks out those pitches, compares them with the standard Earth model (PREM), resolves the
slowest mode splitting into separate tones because the Earth spins, measures how slowly the "breathing" mode dies
away, and turns the ringing into sound.

**▶ Live demo:** https://faaz-kt.github.io/earth-rings/ (a 3-D globe you can play, with the real recordings)
· **🔊 Listen:** [three weeks of the Earth ringing, sped up 220,500×](media/tohoku/earth_rings_220000x.wav)
· [the football mode alone, 441,000×](media/tohoku/football_mode_441000x.wav)
· [watch and listen (video)](media/tohoku/listen_and_watch.mp4)

<p align="center"><img src="media/mode_shapes.gif" width="520" alt="Animated mode shapes: the breathing mode 0S0 and the football mode 0S2"></p>

## Results (Tohoku 2011, 101 stations of the Global Seismographic Network)

**Read this first: three deviations from the pre-registered plan.** The plan ([PLAN.md](PLAN.md)) was locked before
any real data was downloaded. Three of its rules turned out to be broken and were changed afterwards. Every change,
and every run, is logged with times and reasons in the plan's "Changes" section:

1. **Station-quality rule (after run 1).** The locked rule dropped any record with a sample more than 20× the
   window's typical level. On real data it threw out 88 of 101 stations, because the earthquake's own surface
   waves, still circling the Earth 5–10 hours later, look like "glitches" to that rule. It was replaced by a
   local rule (an hour that is >30× louder than the hours around it). The new rule was checked first on a harder
   synthetic test that reproduces the failure. Run 1's results (on 7 stations) are kept and reported.
2. **Q of the breathing mode (after run 2).** The locked method averaged the decay curve over stations; a few
   broken readings made Q infinite. It was replaced by a median over stations, checked first on synthetic data.
3. **Singlet picker (after run 3).** The automated test suite showed that on very clean signals the picker
   counted the Hann taper's side lobes (≤ ~2.7% of a peak) as extra peaks. A side-lobe rule was added (a peak under
   8% of a taller neighbour within ±12 µHz doesn't count), checked on synthetics (0 false peaks in 180 clean
   records). **T2 still passes:** re-run with the new rule (run 4), Tohoku gives the identical 4 singlets. As an
   extra check, re-stacking with a Blackman–Harris taper (side lobes ~100,000× weaker) puts all 4 within 0.03 µHz
   of the same frequencies. The replications used only the final rules.

Also corrected after the run (no rule changed): the PREM reference for 0S0 in the plan (814.31 µHz) was misread from
a garbled table; PREM's value is 814.664 µHz. Both comparisons are shown.

| Test (pre-registered) | Prediction | Measured | Verdict |
|---|---|---|---|
| T1 · breathing mode 0S0 frequency | within 0.5% of PREM | **814.65 µHz**: −0.002% from PREM 814.664 (+0.041% from the plan's misread 814.31) | ✅ pass |
| T1 · football mode 0S2 frequency | within 0.5% of PREM 309.28 µHz | **309.23 µHz** (mean of the 4 resolved singlets), −0.016% · locked estimator (amplitude-weighted centre of the band) 309.28 | ✅ pass |
| T2 · 0S2 splits | ≥ 3 resolved peaks | **4 singlets**: 300.02, 304.62, 313.86, 318.43 µHz (34 good-signal stations, 8-day window) | ✅ pass |
| T3 · splitting width | 18.44 µHz (rotation, Dahlen & Sailor 1979) | **18.41 µHz** (−0.2%) | ✅ agrees |
| T4 · Q of 0S0 | PREM: 5327 | **5763** (95% range 5652–5892) | ❌ not consistent with PREM |

**What the Q result means.** The breathing mode rings *longer* than PREM says. That is the same direction as
earlier measurements, but our value is also about 5% above the most precise ones, from superconducting
gravimeters after Sumatra 2004 (5506 ± 19 with 13 instruments; 5455 ± 17 with 16), and agrees with an older
seismometer stack (5700 ± 285, Riedesel et al. 1980). Likely reasons our number sits higher: seismometers record
0S0 less cleanly than gravimeters, our record is 3 weeks rather than 5, and the method (peak heights in 48-hour
windows) is simple. For Sumatra itself, the same earthquake those gravimeters recorded, our seismometers give
5634 (5522–5804): closer, but the interval still sits just above theirs. We treat our values as "PREM's Q is too low" rather than a precise new value; a longer record (30+ days) and a correction for air-pressure noise are the obvious next checks.

**Why the middle singlet (m = 0) is missing (possible reason, not proven).** How hard an earthquake "hits" each
singlet depends on where it is relative to Earth's spin axis. The m = 0 pattern goes like 3cos²θ − 1, which has a
nodal line at 35.3° latitude, close to Tohoku (38.3° N): there |Y₂⁰| is ~8× smaller than for m = ±1. But a
shallow-dipping thrust like Tohoku also excites modes through the *slope* of the pattern, and for m = 0 that slope is
the largest of all at Tohoku; it only drops out if the mode's shear stress is tiny at ~20 km depth. Our 34 stations
are not unusually blind to m = 0. Settling it needs a full excitation calculation (future work).

**How stable is Q?** Fitting different spans of the same 3 weeks gives Q between 5574 (first 10 days) and 5920
(first 15 days), so about ±3% (exploratory check, logged in PLAN.md).

**Also measured (reported, not tested):** 0S3 and 0S4 are split too, so the "highest peak" rule lands on an outer
singlet (0S3: 472.65 µHz, +0.87%; 0S4: 649.45 µHz, +0.37%); 1S0: 1631.58 µHz (+0.015%).

## Replications: two more giant earthquakes, same code

![0S2 split into singlets after three earthquakes](media/three_quakes_0S2.png)

| | Tohoku 2011 | Maule, Chile 2010 | Sumatra 2004 |
|---|---|---|---|
| Stations (records / 0S2 good-signal) | 101 / 34 | 96 / 17 | 76 / 33 |
| T1 · 0S0 (PREM 814.664 µHz) | 814.647 µHz ✅ | 814.655 µHz ✅ | 814.661 µHz ✅ |
| T1 · 0S2 (PREM 309.28 µHz) | 309.23 (singlet mean) ✅ | 309.16 (singlet mean) ✅ | **309.25 (m = 0 itself)** ✅ |
| T2 · singlets (µHz) | 300.02 · 304.62 · 313.86 · 318.43 ✅ | 299.90 · 304.59 · 313.84 · 318.30 ✅ | 299.97 · **309.25** · 313.77 · 318.44 ✅ |
| T3 · width (theory 18.44 µHz) | 18.41 ✅ | 18.40 ✅ | 18.46 ✅ |
| T4 · Q of 0S0 (PREM 5327) | 5763 (5652–5892) ❌ | 5765 (5582–5948) ❌ | 5634 (5522–5804) ❌ |

All three earthquakes pass T1–T3, and all three say PREM's Q for 0S0 is too low.

**A natural experiment on the missing singlet.** The m = 0 singlet is missing after the two earthquakes that sit
near its nodal latitude (Tohoku 38.3° N, Maule 35.9° S; the node is at 35.3°) and appears clearly after the one far
from it (Sumatra, 3.3° N). That is what the geometry explanation predicts. It is still not a full excitation
calculation, but three earthquakes agreeing is much stronger than one. (For Sumatra, m = −1 shows as a small bump just
under the 3× noise rule.)

## How it works

1. **Download** ([src/download_data.py](src/download_data.py)): vertical long-period records (LHZ, 1 sample/s)
   from every IU and II station, origin to +21 days, via the IRIS/EarthScope FDSN service. Instrument response
   removed to ground acceleration, resampled to one point per 10 s. Raw data is not stored in this repo.
2. **Spectra** ([src/ringing.py](src/ringing.py), [src/analyse_event.py](src/analyse_event.py)): windows start 5 h
   after the quake; Hann taper, 8× zero padding; each station's spectrum is normalised and the stations are
   stacked. 4-day windows for frequencies, 7/8/10-day windows to split 0S2 (its singlets are only ~4.6 µHz apart,
   so the window must be longer than about 1/4.6 µHz ≈ 2.5 days, with room for the taper).
3. **Splitting**: peaks in the 0S2 band count only if they are tall, well separated and have a real dip between
   them (rule fixed in advance).
4. **Q**: the 0S0 peak in 48-hour windows every 12 h over three weeks; amplitude falls as exp(−π f t / Q).
5. **Test first on fake data with known answers**: [src/synthetic_test.py](src/synthetic_test.py) plants modes
   and a 5-singlet 0S2 in fake records (results in [results/synthetic](results/synthetic));
   [src/synthetic_quality_test.py](src/synthetic_quality_test.py) adds surface waves and glitches. On an unsplit
   "null" Earth the method never invented extra peaks (10/10).
6. **Media**: [src/make_media.py](src/make_media.py) (figure, audio, video), [src/animate_modes.py](src/animate_modes.py)
   (mode shapes), [docs/index.html](docs/index.html) (live demo).

## Reproduce

```bash
pip install -r requirements.txt
python src/synthetic_test.py                          # pipeline check on fake data
python src/download_data.py tohoku2011 --out data     # ~100 stations, a few hundred MB
python src/analyse_event.py data/tohoku2011/prepared results/tohoku2011
python src/make_media.py results/tohoku2011 media/tohoku
```

## Data and references

- Seismic data: IRIS Data Management Center / EarthScope Consortium. Global Seismographic Network networks IU
  (Albuquerque Seismological Laboratory/USGS, doi:10.7914/SN/IU) and II (Scripps Institution of Oceanography,
  doi:10.7914/SN/II).
- PREM: Dziewonski & Anderson (1981), *Phys. Earth Planet. Inter.* 25, 297–356.
- 0S2 splitting parameters: Dahlen & Sailor (1979), *Geophys. J. R. Astr. Soc.* 58; observed singlets:
  Häfner & Widmer-Schnidrig (2013), *Geophys. J. Int.* 192, 285.
- 0S0 Q after Sumatra 2004: *Earth, Planets and Space* study with 13 superconducting gravimeters (Q 5506 ± 19);
  IGETS study with 16 gravimeters, *Geodesy and Geodynamics* (Q 5455 ± 17).

The locked plan is [PLAN.md](PLAN.md). Its locked text (before the "Changes" entries) has SHA-256
`42fc8d1f…a7e104` ([PLAN.sha256](PLAN.sha256)); a copy of that version is kept outside the repo.

## Credits

A project by Faaz Abdulla. Built with Claude (Anthropic), which wrote the code and helped with the analysis and
write-ups. The interactive demo was first drafted with Gemini (Google) and then checked and corrected with Claude.
The test suite and CI ([tests/](tests/), [.github/workflows/tests.yml](.github/workflows/tests.yml)) were written by
GitHub Copilot (PR #2) and reviewed with Claude. MIT licence.
