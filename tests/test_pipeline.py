from types import SimpleNamespace

import numpy as np
import pytest

import analyse_event
import download_data
import ringing as R

DAY = 86400.0


def test_peak_picking_recovers_planted_modes():
    dt = 100.0
    t = np.arange(0, 4 * DAY, dt)
    planted = (309.28e-6, 814.6e-6)
    rng = np.random.default_rng(2026)
    signal = sum(
        np.exp(-np.pi * f * t / 5300) * np.cos(2 * np.pi * f * t + phase)
        for f, phase in zip(planted, (0.3, 1.1))
    )
    signal += rng.normal(0, 0.02, t.size)
    f, amp = R.hann_spectrum(signal, dt)

    for expected in planted:
        measured, _ = R.peak_near(f, amp, expected)
        assert abs(measured - expected) / expected <= 0.005


def test_five_singlets_require_long_window_to_resolve():
    dt = 1000.0
    t = np.arange(0, 10 * DAY, dt)
    singlets = np.array([299.948, 304.612, 309.269, 313.840, 318.429]) * R.UHZ
    rng = np.random.default_rng(2)
    signal = sum(
        0.3 * np.exp(-np.pi * f * t / 510) * np.cos(2 * np.pi * f * t + phase)
        for f, phase in zip(singlets, (0.1, 0.7, 1.3, 2.0, 2.7))
    )
    signal += rng.normal(0, 0.01, t.size)

    counts = {}
    for days in (2, 7):
        x = R.window(signal, dt, 0, days * DAY)
        f, amp = R.hann_spectrum(x, dt)
        counts[days] = len(R.resolved_peaks(f, amp)[0])

    assert counts[7] == 5
    assert counts[2] < 5


def test_q_estimate_and_bootstrap_interval_cover_planted_value():
    dt = 100.0
    t = np.arange(0, 21 * DAY, dt)
    f0 = R.PREM["0S0"][0]
    q0 = 5300.0
    rng = np.random.default_rng(42)
    recs = []
    for i in range(12):  # the Q method needs >= 10 stations per window (PLAN.md, Changes)
        x = np.exp(-np.pi * f0 * t / q0) * np.cos(
            2 * np.pi * f0 * t + rng.uniform(0, 2 * np.pi)
        )
        x += rng.normal(0, 0.01, t.size)
        recs.append({"name": str(i), "x": x, "dt": dt, "lat": 0.0, "lon": 0.0})

    result = analyse_event.t4_q(recs, n_boot=200, seed=123)["corrected"]

    assert result["Q"] == pytest.approx(q0, rel=0.01)
    assert result["lo95"] <= q0 <= result["hi95"]


def test_single_peak_does_not_create_spurious_split_peaks():
    # Was xfail: Hann side lobes (~2.7% of the main peak) passed the picker on very
    # clean signals. Fixed by the side-lobe rule in ringing.resolved_peaks (PLAN.md, Changes).
    dt = 100.0
    t = np.arange(0, 8 * DAY, dt)
    f0 = 309.28 * R.UHZ
    rng = np.random.default_rng(7)
    signal = 0.3 * np.exp(-np.pi * f0 * t / 510) * np.cos(2 * np.pi * f0 * t)
    signal += rng.normal(0, 0.01, t.size)
    f, amp = R.hann_spectrum(signal, dt)

    peaks, _ = R.resolved_peaks(f, amp)

    assert len(peaks) == 1
    assert peaks[0][0] == pytest.approx(f0, abs=0.5 * R.UHZ)


def test_quality_check_handles_nan_gaps_at_configured_threshold():
    x = np.sin(np.linspace(0, 8 * np.pi, 1000))
    x[10] = np.nan

    ok, cleaned, info = R.quality_check(x)

    assert ok
    assert info["gap_frac"] == pytest.approx(0.001)
    assert cleaned[10] == pytest.approx(-np.nanmean(x))

    x[:30] = np.nan
    ok, cleaned, info = R.quality_check(x)
    assert not ok
    assert cleaned is None
    assert info["reason"] == "too many gaps"


def test_short_records_are_reported_and_filter_rejects_too_few_samples():
    recs = [{"name": "short", "x": np.ones(3), "dt": 10.0}]
    _, names, amps, log = analyse_event.window_spectra(recs, 0, 100)

    assert names == []
    assert amps.size == 0
    assert log["short"] == "record too short"
    with pytest.raises(ValueError, match="greater than padlen"):
        R.highpass(np.ones(3), 10.0)


def test_zero_length_spectrum_raises_value_error():
    with pytest.raises(ValueError, match="FFT data points \\(0\\)"):
        R.hann_spectrum(np.array([]), 10.0)


def test_downloader_prefers_supported_lhz_location_without_network():
    station = SimpleNamespace(
        channels=[
            SimpleNamespace(code="LHZ", location_code="10"),
            SimpleNamespace(code="LHZ", location_code="00"),
            SimpleNamespace(code="BHZ", location_code="00"),
        ]
    )

    assert download_data.pick_location(station) == "00"
    assert download_data.pick_location(SimpleNamespace(channels=[])) is None


def test_fetch_uses_mocked_seven_day_waveform_chunks(monkeypatch):
    class FakeStream(list):
        pass

    class FakeClient:
        def __init__(self):
            self.calls = []

        def get_waveforms(self, net, sta, loc, channel, start, end):
            self.calls.append((start, end))
            return [(start, end)]

    monkeypatch.setattr(download_data, "Stream", FakeStream)
    client = FakeClient()
    start = 1_000_000
    stream = download_data.fetch(
        client, "IU", "ANMO", "00", start, start + 21 * DAY
    )

    assert len(client.calls) == 3
    assert client.calls[0] == (start, start + 7 * DAY)
    assert client.calls[-1] == (start + 14 * DAY, start + 21 * DAY)
    assert len(stream) == 3
