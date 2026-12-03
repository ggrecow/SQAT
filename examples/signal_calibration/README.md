# About these codes
A digital signal, e.g. read from a `.wav` file, is a sequence of numbers $x(t)$ without units. All SQAT functions, however, expect a sound pressure signal $p(t)$ in Pa. **Calibration** is the step that converts the numbers into Pa. Without it, the computed metrics have no physical meaning.

The codes in this folder explain, with signals generated in the code itself, why calibration is needed and how to do it in SQAT. They are meant to be read and run in order:

| Code | Question | Method in [1] |
| --- | --- | --- |
| [`ex1_why_calibrate.m`](ex1_why_calibrate.m) | Why do I need to calibrate a signal? | |
| [`ex2_calibrator.m`](ex2_calibrator.m) | I recorded a sound level calibrator. How do I use it? | Indirect method (Section 3.3.1) |
| [`ex3_wav_dBFS.m`](ex3_wav_dBFS.m) | I know the full-scale level (dBFS) of my file. What does it mean? | Scaling of WAV files (Section 3.3.2) |
| [`ex4_level_adjustment.m`](ex4_level_adjustment.m) | I have no information about the level, e.g. a file downloaded from the internet. What can I do? | Level adjustment (Section 3.3.3) |

# How to use these codes
All codes are self-contained: the signals are generated within each code, so no sound files are needed. Simply run them to reproduce the figures shown below. Set `save_figs = 1` to save the figures in the `figs` folder.

# The full-scale level (dBFS) in SQAT
A `.wav` file does not store the sound pressure itself, but numbers between -1 and +1: a value of ±1 is the largest the file can represent, i.e. its *full scale*. In SQAT, the link between these numbers and the sound pressure is given by the **full-scale level**, dBFS: the sound pressure level (SPL), in dB SPL, of a signal with an rms value of 1. The signal in Pa is

$$p(t) = x(t) \cdot p_0 \cdot 10^{\mathrm{dBFS}/20}$$

where $p_0 = 20~\mu\mathrm{Pa}$. By default, SQAT assumes dBFS = 94 dB SPL, i.e. that a value of 1 corresponds to 1 Pa. Strictly, 1 Pa corresponds to 93.98 dB SPL, so this assumption is off by 0.02 dB, which is negligible in practice. Most SQAT codes therefore write the equation above as $p(t) = x(t) \cdot 10^{(\mathrm{dBFS}-94)/20}$, while `calibrate.m` and [1] use the exact form.

The three calibration methods described in [1] are just different ways to find dBFS:

| Code | Information available | dBFS |
| --- | --- | --- |
| [`ex2_calibrator.m`](ex2_calibrator.m) | Recording $x_\mathrm{cal}$ of a calibrator with level $L_\mathrm{cal}$ | $\mathrm{dBFS} = L_\mathrm{cal} - 20\log_{10}(x_{\mathrm{cal,rms}})$ |
| [`ex3_wav_dBFS.m`](ex3_wav_dBFS.m) | dBFS used to write the file | known, e.g. $\mathrm{dBFS} = 94~\mathrm{dB~SPL} - L_\mathrm{att}$ |
| [`ex4_level_adjustment.m`](ex4_level_adjustment.m) | None: assume a level $L_\mathrm{out}$ for (a part of) the signal, $x_\mathrm{ref}$ | $\mathrm{dBFS} = L_\mathrm{out} - 20\log_{10}(x_{\mathrm{ref,rms}})$ |

Here, $L_\mathrm{att}$ is the attenuation level, in dB, applied to a signal before writing it to a `.wav` file, defined as a negative value. For example, $L_\mathrm{att} = -10$ dB yields dBFS = 104 dB SPL (Section 3.3.2 and Eq. (3.2) of [1]). The first and last cases are computed by the [`calibrate.m`](../../utilities/calibrate.m) function, described in the next section.

> [!NOTE]
> **dBFS in SQAT is not the dBFS of audio software.** In audio engineering, 0 dBFS usually refers to a full-scale *sinusoid* (peak value of 1, rms value of 0.707) [3]. In SQAT, dBFS refers to an rms value of 1. With the default dBFS = 94 dB SPL, the largest sinusoid that fits in a file therefore has 91 dB SPL.

> [!TIP]
> In the SQAT GUI ([`gui/SQAT_GUI.m`](../../gui/SQAT_GUI.m)), the calibration dialog offers the same three options: *Full-scale level (dBFS)*, *Calibrator recording* and *Relative level*.

# The `calibrate.m` function
The [`calibrate.m`](../../utilities/calibrate.m) function converts the numbers $x$ into Pa using a reference signal $x_\mathrm{ref}$ whose level $L_\mathrm{ref}$ is known (calibrator recording) or assumed (level adjustment):

```matlab
[p, CalFactor, dBFS] = calibrate(x, x_ref, L_ref);
```

With $N$ samples in the reference signal, the function computes the rms value of the reference signal

$$x_\mathrm{ref,rms} = \sqrt{\frac{1}{N} \sum_{n=1}^{N} x_\mathrm{ref}^2[n]}$$

Then, the calibration factor and the calibrated output signal $p[n]$, in Pa, are given by

$$\mathrm{CalFactor} = \frac{p_0 \cdot 10^{L_\mathrm{ref}/20}}{x_\mathrm{ref,rms}} \qquad p[n] = \mathrm{CalFactor} \cdot x[n]$$

and the full-scale level

$$\mathrm{dBFS} = L_\mathrm{ref} - 20\log_{10}(x_\mathrm{ref,rms})$$

so that $\mathrm{CalFactor} = p_0 \cdot 10^{\mathrm{dBFS}/20}$, as in the previous section. 

`CalFactor` is the sound pressure, in Pa, represented by a value of 1. It is chosen so that the calibrated reference signal has exactly the level $L_\mathrm{ref}$. In practice:
- **Only the level changes:** the calibration is a single gain, so the waveform and the spectrum of the signal keep their shape.
- **The rms value covers the whole `x_ref`:** silence, handling noise or a DC offset in `x_ref` bias the result. For example, a DC offset of 0.05 in a calibrator recording with an rms value of 0.1 yields a 1-dB error. Trim the reference signal and remove any DC offset (e.g. `x_ref - mean(x_ref)`) beforehand.
- **Several channels can be calibrated at once:** provide one column per channel. Each channel then gets its own `CalFactor` and dBFS.

The reference signal `x_ref` is either the calibrator recording, with `L_ref` the calibrator level (Section 2), or (a part of) the signal itself, with `L_ref` the assumed level (Section 4). Substituting dBFS into the first equation of the previous section yields Eqs. (3.1) and (3.3) of [1], respectively.

# 1. Why calibrate?
[`ex1_why_calibrate.m`](ex1_why_calibrate.m) generates a 1-kHz tone with an rms value of 0.1, as it could be stored in a `.wav` file, and converts the *same numbers* to Pa assuming different dBFS values. For each assumption, the SPL and the loudness ([`Loudness_ISO532_1`](../../psychoacoustic_metrics/Loudness_ISO532_1/Loudness_ISO532_1.m)) are computed.

The SPL simply follows the assumed dBFS (a), but the loudness does not (b): it roughly doubles every 10 dB. The same file yields 1 sone (40 dB SPL, the reference condition of ISO 532-1 [2]) or 65 sone (100 dB SPL), depending only on the assumption. Psychoacoustic metrics depend non-linearly on the level, so **a wrong level cannot be corrected afterwards by an offset**: the signal must be calibrated before computing them.

<img src='figs/ex1_why_calibrate.png' width=600>

# 2. Calibration using a sound level calibrator
[`ex2_calibrator.m`](ex2_calibrator.m) generates the sound pressure of a calibrator (94 dB SPL, 1 kHz) and of a sound to be measured (500-Hz tone burst, 70 dB SPL). Both are "recorded" by a measurement chain (microphone, amplifier and analog-to-digital converter) whose gain is unknown. Because the level of the calibrator is known, the whole chain can be treated as a black box [1]:

```matlab
L_cal = 94;                                                     % level of the calibrator (dB SPL)
[p, CalFactor, dBFS] = calibrate(x, x_cal(idx_stable), L_cal);
```

Without calibration, the recording reads about 29 dB too low in this example (this value depends only on the gain chosen for the simulated chain). After calibration, the SPL matches the true level (b). The dBFS returned by `calibrate.m` is the full-scale level of the measurement chain: any other file recorded with the same setup and settings can be converted to Pa using this value.

**Use only the stable part of the calibrator recording** (blue in (a)). `calibrate.m` uses the rms value of the whole reference signal. In this example, keeping the 2 s of silence at the start of the 10-s recording yields a calibration that is 1 dB off.

<img src='figs/ex2_calibrator.png' width=600>

Further recommendations:
- record the calibrator with the same setup and settings (gain, sampling frequency) as the measurement, and record it again if anything changes;
- calibrate each channel (microphone) separately;
- do not normalize or change the gain of a file in an audio editor after calibration, as this changes its dBFS.

# 3. Full-scale level (dBFS) and .wav files
[`ex3_wav_dBFS.m`](ex3_wav_dBFS.m) generates a 1-kHz tone with 100 dB SPL, whose peaks reach 2.8 Pa, and writes it to a 16-bit `.wav` file using dBFS = 94 dB and dBFS = 110 dB:

```matlab
audiowrite(fname, p / 10^((dBFS-94)/20), fs);  % writing: Pa -> numbers
x = audioread(fname);  p = x * 10^((dBFS-94)/20);  % reading: numbers -> Pa
```

A fixed-point `.wav` file (e.g. 16 or 24 bit) can only store values between -1 and +1, and MATLAB clips any value outside this range (with a warning). With the default dBFS = 94 dB, the tone is clipped (a): it is read back with a wrong level (93.3 instead of 100 dB SPL) and with harmonics that were not present in the original signal (b). With dBFS = 110 dB, the signal fits in the file and is read back correctly. The dBFS used to write a file must be known to read it: the same file read with the default dBFS = 94 dB yields 84 dB SPL, i.e. 16 dB too low.

**In practice**, when performing experimental measurements, the input range (gain) of the measurement system, i.e. of its analog-to-digital converter, sets the dBFS of the measured signal, whatever file format is later used to store it. It must be chosen before measuring, because clipping cannot be undone afterwards:
- estimate the highest level expected, and set the input range so that the *peaks*, not only the rms level, stay below full scale. A tone peaks 3 dB above its rms level, and impulsive sounds much more, so leave a margin;
- do not choose a much higher range than needed, otherwise quiet parts of the signal end up close to the noise floor of the measurement system. A 24-bit analog-to-digital converter helps: in theory, it covers about 144 dB below full scale (16 bit: about 96 dB), which leaves room for a generous margin;
- when storing the measured signal in a `.wav` file, choose the dBFS of the file in the same way, as shown above, preferably using 24 bit.

> [!NOTE]
> 32-bit floating-point `.wav` files can, in principle, store values beyond ±1 and are therefore less prone to clipping. The dBFS used to write them must still be known to read them correctly.

<img src='figs/ex3_wav_dBFS.png' width=600>

# 4. Level adjustment (no calibration information)
[`ex4_level_adjustment.m`](ex4_level_adjustment.m) generates a "downloaded" file: a 2.5-s noise burst within a 10-s file, normalized to a peak value of 0.99, as done by many audio editors. Its original level is unknown, so it cannot be recovered. Read with the default dBFS = 94 dB, it yields an arbitrary level (grey in (b)). What can be done is to assume a level, $L_\mathrm{out}$ = 65 dB SPL, and adjust the signal to it, using the signal itself as reference:

```matlab
L_out = 65;                             % assumed level (dB SPL)
p = calibrate(x, x(idx_burst), L_out);  % reference: the noise burst only
```

`calibrate.m` sets the rms value of the reference signal to $L_\mathrm{out}$. If the whole file is used as reference, the silence is included in the rms value, and the noise burst ends up 6 dB louder than intended (red in (b)), i.e. $10\log_{10}(10~\mathrm{s} / 2.5~\mathrm{s})$. **Choose the reference part of the signal on purpose.**

Results obtained after level adjustment are only valid under the assumed level. This approach is mainly useful to compare different signals at the same level, or to set the level of synthetic signals.

<img src='figs/ex4_level_adjustment.png' width=600>

# References
[1] Felix Greco, G. (2026). Sound quality analysis of virtual aircraft prototypes: framework development and application. Doctoral thesis, Technische Universität Braunschweig, Section 3.3. DOI: [10.24355/dbbs.084-202512262308-0](https://doi.org/10.24355/dbbs.084-202512262308-0)

[2] ISO 532-1:2017. Acoustics — Methods for calculating loudness — Part 1: Zwicker method. International Organization for Standardization, Geneva, Switzerland.

[3] AES17-2020. AES standard method for digital audio engineering — Measurement of digital audio equipment. Audio Engineering Society, New York, USA.

# Log
Author: Gil Felix Greco, November 2026 (README revised in December 2026).

AI disclosure: development of the codes and of this README assisted by Claude Opus 5.5 (Anthropic). All codes were verified by the authors.
