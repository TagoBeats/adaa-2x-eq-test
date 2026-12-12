# Can a fixed EQ make ADAA 2x as good as ADAA 4x?

First order ADAA (antiderivative antialiasing) has one known side effect: below the clipping knee it acts as a two-tap average, so the high end rolls off as `cos(pi f / fs_os)`. From 44.1 kHz that is about 2.4 dB at 20 kHz at 2x and 0.56 dB at 4x.

The idea: run ADAA at 2x and undo the rolloff with a fixed EQ. That could land under the CPU cost of ADAA 4x. This repo tests it.

## Result

Everything below is one run of `adaa_2x_comp.py`, full output in [results.md](results.md).

| Config | Alias level (mean, lower is cleaner) | 3rd harmonic vs plain 8x | Response at 15 kHz |
| :--- | :--- | :--- | :--- |
| plain 4x | -42.1 dB | n/a | flat |
| ADAA 2x | -44.9 dB | -0.4 dB | -1.3 dB |
| ADAA 2x + EQ after the clipper | -43.3 dB | +0.8 dB | flat |
| ADAA 2x + EQ before the clipper | -44.9 dB | -0.4 dB | flat |
| ADAA 4x | -51.1 dB | -0.1 dB | -0.3 dB |

- **The EQ fixes the frequency response**, up to about 15 kHz, before or after the clipper.
- **It does not fix the aliasing.** ADAA 2x stays about 6 dB above ADAA 4x on average, and about 19 dB above it for an 11 kHz fundamental. The extra oversampling buys alias suppression, and an EQ cannot give that back.
- **EQ after the clipper is the worse placement.** It boosts the aliases too and overshoots the 3rd harmonic by 0.8 dB. ADAA smooths the input first and the curve creates the harmonics afterwards, so the harmonics never lost the high end the EQ is trying to restore. A pre-EQ leaves both numbers alone.
- **ADAA 2x with a pre-EQ still beats plain 4x** on aliasing (-44.9 vs -42.1 dB), so it is a candidate for a cheaper mode, not a replacement for ADAA 4x.

## What is not covered

- **CPU is not measured in this repo.** ADAA is a sample recursion, a numpy timing would measure numpy. A separate C++ benchmark in my plugin code (private, so not reproducible from here) measured the clip core on an Apple M1 Pro (Release build, 48 kHz stereo, three runs): ADAA 2x with the 3-tap EQ in front of the clipper costs about 0.50 to 0.52 of ADAA 4x, and the EQ itself adds about 3 percent on top of ADAA 2x. In the full plugin chain, where roughly 150 ns per sample of other processing stays the same, ADAA 2x comes out at about 0.80 of ADAA 4x. One machine, one day.
- Sine test signals at 44.1 kHz, three curves (FL soft clipper, hard clip, tanh), drives of 6 to 24 dB. Real material and a listening test are the next step and are not part of this repo.
- The 3-tap FIR is a least squares fit and stays within about 0.3 dB up to 15 kHz. A biquad would fit better, it is not tested.
- Above about 18 kHz the transition band of the resampler dominates, ADAA 4x itself sits at -4 dB at 20 kHz.

## Variants

- `ideal`: 101 tap linear phase FIR of the full inverse `1 / cos(pi f / (2 sr))`. Upper bound for any fixed EQ.
- `fir3`: 3 tap symmetric FIR, least squares fit of the inverse up to 20 kHz.
- `pre`: the same filters placed before the clipper.

The alias metric is the energy that is neither the fundamental nor one of its harmonics, relative to the fundamental (`alias_nmr_db` in tagodsp).

## Run it

```
uv run adaa_2x_comp.py
```

Needs [uv](https://docs.astral.sh/uv/). It pulls [tagodsp](https://github.com/TagoBeats/tagodsp) from GitHub, which provides the clipper, the ADAA implementation and the metrics. The run itself takes about 6 seconds (measured once on an Apple Silicon Mac with the dependencies already cached), a first run from a fresh clone took about 70 seconds because it installs them. `uv.lock` pins the tagodsp commit the numbers in `results.md` come from.

ADAA after Parker, Zavalishin, Le Bivic, "Reducing the Aliasing of Nonlinear Waveshaping Using Continuous-Time Convolution", DAFx-16.

MIT license, see tagodsp.
