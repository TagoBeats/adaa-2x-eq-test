"""ADAA 2x plus a fixed compensation EQ against ADAA 4x.

Question (LinkedIn comment on the ADAA write-up, 2026-12): below the knee ADAA
first order is the two-tap average, |H| = cos(pi f / fs_os). A fixed EQ after
downsampling could undo that, so ADAA 2x plus EQ might reach ADAA 4x quality
at roughly half the clip-core cost.

This script tests the part that numpy can answer: frequency response below the
knee, alias level, and fidelity of the 3rd harmonic. CPU is NOT measured here
(ADAA is a recursion, a numpy timing would measure numpy), that is a C++ job.

Compensation variants:
    ideal  101 tap linear phase FIR on the full inverse 1 / cos(pi f / (2 sr)).
           Upper bound for any fixed EQ, not a candidate.
    pre    the same filters placed BEFORE the clipper instead of after it.
    fir3   3 tap symmetric FIR, least squares fit of the inverse up to 20 kHz.
           Costs 3 MACs per sample at the base rate.

Usage:
    uv run adaa_2x_comp.py
"""

import numpy as np
from scipy.signal import firwin2

from tagodsp.analysis.alias_metrics import alias_nmr_db, harmonic_level_db
from tagodsp.distortion.adaa import ADAAClipper
from tagodsp.distortion.clipper import Clipper



def markdown_table(rows, columns) -> str:
    """Dict rows as a Markdown table. columns: (key, header) pairs."""
    out = ["| " + " | ".join(c[1] for c in columns) + " |",
           "| " + " | ".join([":---"] * len(columns)) + " |"]
    for row in rows:
        out.append("| " + " | ".join(
            format(row[c[0]], "+.2f") if isinstance(row[c[0]], float) else str(row[c[0]])
            for c in columns) + " |")
    return "\n".join(out)


SR = 44100
N = 2**15
THRESHOLD = 67 / 128
CURVES = ("fl", "hard", "tanh")
FREQS = (1000.0, 5000.0, 11000.0)
DRIVES_DB = (6.0, 12.0, 18.0, 24.0)
FIT_MAX_HZ = 20000.0
H3_COLS = ("ADAA 2x", "ADAA 2x + fir3", "ADAA 2x + ideal",
           "ADAA 2x + pre fir3", "ADAA 2x + pre ideal", "ADAA 4x")


def inverse_cos(f: np.ndarray, factor: int = 2, sr: int = SR) -> np.ndarray:
    """Magnitude that undoes the ADAA first order rolloff at oversample=factor."""
    return 1.0 / np.cos(np.pi * f / (factor * sr))


def design_ideal(taps: int = 101, sr: int = SR) -> np.ndarray:
    f = np.linspace(0.0, sr / 2, 512)
    return firwin2(taps, f, inverse_cos(f, sr=sr), fs=sr)


def design_fir3() -> np.ndarray:
    """h = [-a, 1 + 2a, -a] with a fitted so |H| tracks the inverse up to 20 kHz.

    |H(w)| = (1 + 2a) - 2a cos(w) = 1 + 2a (1 - cos w), linear in a, so least
    squares has a closed form.
    """
    f = np.linspace(0.0, FIT_MAX_HZ, 400)
    w = 2 * np.pi * f / SR
    basis = 2.0 * (1.0 - np.cos(w))
    target = inverse_cos(f) - 1.0
    a = float(basis @ target / (basis @ basis))
    return np.array([-a, 1.0 + 2.0 * a, -a])


def apply_fir(h: np.ndarray, y: np.ndarray) -> np.ndarray:
    return np.convolve(y, h, mode="same")


def gain_db(h: np.ndarray, f: np.ndarray) -> np.ndarray:
    w = 2 * np.pi * f / SR
    k = np.arange(len(h)) - (len(h) - 1) / 2
    return 20 * np.log10(np.abs((h[None, :] * np.exp(-1j * w[:, None] * k[None, :])).sum(1)))


def adaa(curve: str, factor: int, drive: float) -> ADAAClipper:
    return ADAAClipper(curve=curve, threshold=THRESHOLD, oversample=factor, drive_db=drive)


def configs(h3: np.ndarray, hi: np.ndarray):
    """(label, process(x, curve, drive))."""
    return (
        ("plain 4x", lambda x, c, d: Clipper(c, THRESHOLD, 4, d).process(x)),
        ("plain 8x", lambda x, c, d: Clipper(c, THRESHOLD, 8, d).process(x)),
        ("ADAA 2x", lambda x, c, d: adaa(c, 2, d).process(x)),
        ("ADAA 2x + fir3", lambda x, c, d: apply_fir(h3, adaa(c, 2, d).process(x))),
        ("ADAA 2x + ideal", lambda x, c, d: apply_fir(hi, adaa(c, 2, d).process(x))),
        ("ADAA 2x + pre fir3", lambda x, c, d: adaa(c, 2, d).process(apply_fir(h3, x))),
        ("ADAA 2x + pre ideal", lambda x, c, d: adaa(c, 2, d).process(apply_fir(hi, x))),
        ("ADAA 4x", lambda x, c, d: adaa(c, 4, d).process(x)),
    )


def linear_response(cfgs) -> str:
    """Gain of a sine well below the knee, coherent bins so the FFT is exact."""
    rows = []
    for target in (1000.0, 5000.0, 10000.0, 15000.0, 18000.0, 20000.0):
        k = int(round(target * N / SR))
        f = k * SR / N
        t = np.arange(N) / SR
        x = 0.2 * np.sin(2 * np.pi * f * t)
        row = {"freq": f"{target / 1000:g} kHz"}
        for label, proc in cfgs:
            if label.startswith("plain"):
                continue
            y = proc(x, "fl", 0.0)
            amp = 2 * np.abs(np.fft.rfft(y)[k]) / N
            row[label] = 20 * np.log10(amp / 0.2)
        rows.append(row)
    labels = [c[0] for c in cfgs if not c[0].startswith("plain")]
    return markdown_table(rows, [("freq", "Frequency"), *[(c, c) for c in labels]])


def alias_grid(cfgs):
    t = np.arange(N) / SR
    rows = []
    for curve in CURVES:
        for freq in FREQS:
            x = np.sin(2 * np.pi * freq * t)
            for drive in DRIVES_DB:
                for label, proc in cfgs:
                    rows.append(
                        dict(curve=curve, freq=freq, drive=drive, config=label,
                             alias=alias_nmr_db(proc(x, curve, drive), SR, freq))
                    )
    return rows


def mean(rows, label, **flt):
    sel = [r["alias"] for r in rows if r["config"] == label
           and all(r[k] == v for k, v in flt.items())]
    return float(np.mean(sel))


def h3_fidelity(cfgs) -> str:
    """3rd harmonic (15 kHz) of a 5 kHz sine at +11 dB, relative to plain 8x."""
    t = np.arange(N) / SR
    x = np.sin(2 * np.pi * 5000.0 * t)
    proc = dict(cfgs)
    rows = []
    for curve in CURVES:
        ref = harmonic_level_db(proc["plain 8x"](x, curve, 11.0), SR, 15000.0)
        row = {"curve": curve}
        for label in H3_COLS:
            row[label] = harmonic_level_db(proc[label](x, curve, 11.0), SR, 15000.0) - ref
        rows.append(row)
    return markdown_table(rows, [("curve", "Curve"), *[(c, c) for c in H3_COLS]])


def main() -> None:
    h3, hi = design_fir3(), design_ideal()
    cfgs = configs(h3, hi)

    f = np.array([1e3, 5e3, 10e3, 15e3, 20e3])
    print("# ADAA 2x plus compensation EQ vs ADAA 4x\n")
    print(f"fir3 taps: {np.round(h3, 5).tolist()}")
    print("target (inverse cos, dB):", np.round(20 * np.log10(inverse_cos(f)), 2).tolist())
    print("fir3 gain (dB):         ", np.round(gain_db(h3, f), 2).tolist())
    print("ideal gain (dB):        ", np.round(gain_db(hi, f), 2).tolist())

    print("\n## Frequency response below the knee (fl curve, 0.2 amplitude, no drive), dB\n")
    print(linear_response(cfgs))

    rows = alias_grid(cfgs)
    labels = [c[0] for c in cfgs]
    print(f"\n## Alias level, mean over {len(rows) // len(labels)} cases per configuration (dB, lower is cleaner)\n")
    table = []
    for label in labels:
        r = {"config": label, "alle": mean(rows, label)}
        for c in CURVES:
            r[c] = mean(rows, label, curve=c)
        for fr in FREQS:
            r[f"{fr / 1000:g}k"] = mean(rows, label, freq=fr)
        table.append(r)
    cols = [("config", "Config"), ("alle", "Mean"),
            *[(c, c) for c in CURVES], *[(f"{fr / 1000:g}k", f"{fr / 1000:g} kHz") for fr in FREQS]]
    print(markdown_table(table, cols))

    print("\n## 3rd harmonic vs plain 8x (5 kHz, +11 dB), dB\n")
    print(h3_fidelity(cfgs))


if __name__ == "__main__":
    main()
