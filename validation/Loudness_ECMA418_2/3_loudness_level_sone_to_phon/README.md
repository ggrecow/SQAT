# Loudness level of the ECMA-418-2 loudness model: from sone_HMS to phon_HMS

ECMA-418-2:2025 [1] gives loudness in sone_HMS and defines no conversion to loudness level. SQAT uses the conversion functions of the RefMap repository [7], as for the rest of its ECMA-418-2 implementation: [`shmSone2Phon`](../../../utilities/ECMA418_2/shmSone2Phon.m) and its inverse [`shmPhon2Sone`](../../../utilities/ECMA418_2/shmPhon2Sone.m), which in SQAT share the lookup table in [`shmLoudnessLevelTable`](../../../utilities/ECMA418_2/shmLoudnessLevelTable.m). This folder explains how the conversion is obtained and verifies it: the script [`Loudness_ECMA418_2_sone_to_phon.m`](Loudness_ECMA418_2_sone_to_phon.m) computes the table, runs six checks with a PASS or FAIL verdict, and prints the table for `shmLoudnessLevelTable`.

In SQAT, the resulting unit is labelled phon_HMS, by analogy with sone_HMS, tu_HMS and Bark_HMS. **It is not a unit defined by ECMA-418-2.**

# 1. The problem

ISO 532-1:2017 [2] does define a conversion between loudness and loudness level. Its Formulae (1)-(3) state that loudness doubles every 10 phon above 40 phon, which SQAT implements in [`sone2phon_local`](../../../utilities/sone2phon_local.m) and [`phon2sone_local`](../../../utilities/phon2sone_local.m). That relation describes the Zwicker model, though, and it does not transfer to other loudness models. Each model has its own relation between loudness and level, and the relations diverge away from 40 phon [3, Fig. 1].

The model of ECMA-418-2 grows faster than the Zwicker model above 40 phon. For a 1-kHz tone it needs about 12 to 15 phon per doubling of loudness from 40 to 100 phon, not 10. Converting sone_HMS with the ISO 532-1 formula therefore gives a wrong loudness level:

| level of the 1-kHz tone = true loudness level (dB SPL) | N (sone_HMS) | phon per doubling | N (sone_HMS) converted with ISO 532-1 Formulae (1)-(3) (phon) |
| --- | --- | --- | --- |
| 20 | 0.235 | 7.1 | 24.1 |
| 40 | 1.000 | 11.8 | 40.0 |
| 60 | 2.79 | 14.7 | 54.8 |
| 80 | 7.42 | 13.6 | 68.9 |
| 100 | 21.5 | 12.2 | 84.2 |
| 120 | 73.5 | 10.5 | 102.0 |
| 130 | 144 | 10.1 | 111.7 |

The last column converts the loudness of the second column with the ISO 532-1 formulae (`sone2phon_local`). The loudness level of a 1-kHz tone is, by definition, its sound pressure level, so the last column should equal the first. <!-- The error reaches -15.8 phon at 100 dB SPL and -18.3 phon at 130 dB SPL. Differences of loudness level are wrong too: above 40 phon they are underestimated by up to about 30 %. -->

| Loudness of the 1-kHz tone versus loudness level | Phon per doubling of loudness |
| -------------- | -------------- |
| ![](figs/Loudness_ECMA418_2_sone_to_phon.png) | ![](figs/Loudness_ECMA418_2_phon_per_doubling.png) |

# 2. The conversion

Loudness level is defined by a matching to a reference sound (ISO 226:2023 [4], 3.3; ISO 532-1:2017, 3.16-3.17). The loudness level of a sound is the sound pressure level of a frontally incident 1-kHz plane wave that is as loud as the sound. Applied to a loudness model, the loudness level of a value N is the level of the 1-kHz tone that **the same model** predicts to have loudness N. Sottek et al. [5] use the same matching to the 1-kHz tone to obtain the equal-loudness-level contours of the model (see [1_equal_loudness_level_contours](../1_equal_loudness_level_contours)).

The script computes the loudness of 1-kHz tones with [`Loudness_ECMA418_2`](../../../psychoacoustic_metrics/Loudness_ECMA418_2/Loudness_ECMA418_2.m): free-frontal field, 2-s tones, power-averaged single value with `time_skip` = 304 ms (Section 8.1.4 of [1]). Each pair (level, loudness) is a point of the relation, and together they form the table of `shmLoudnessLevelTable`. The levels are those of the RefMap table: 67 levels from -2.5 to 130 dB SPL, in steps of 0.2 to 1.5 dB below 10 dB SPL and 2.5 dB above. Between the points, `shmSone2Phon` and `shmPhon2Sone` interpolate linearly in loudness. The values computed in SQAT agree with the RefMap [7] (as of 22.12.2026) values within 0.05 % in loudness, or 0.007 phon in loudness level. 

<!-- Between the points, `shmSone2Phon` and `shmPhon2Sone` interpolate linearly in loudness. The relation is curved in that form, so the interpolation is least accurate halfway between two points; with steps of up to 2.5 dB the error stays below 0.1 phon (check 5). Interpolating in log2(N), where the relation is close to a straight line, or with a cubic would reduce that error, but by amounts far below the resolution to which loudness level is reported.--> 

The conversion behaves as follows outside the computed points:

- **Down to 0 sone**: the first point of the table, -5 phon at 0 sone, is set rather than computed, so that the interpolation covers the whole range down to 0 sone. The model gives a loudness above zero for any sound that is not digital silence (0.013 sone_HMS for a 0-dB tone), so values between 0 and 0.013 sone_HMS come from quiet passages and fades, and are mapped to -5 to 0 phon_HMS. A loudness of exactly 0 sone (digital silence) gives -Inf.

- **Above the table**: values are extrapolated linearly up to 200 sone_HMS (136.09 phon_HMS). A 1-kHz tone at 130 dB SPL is beyond almost any practical case, so this range should not be exceeded. Inputs outside 0 to 200 sone_HMS (or -4.3 to 136.09 phon_HMS) stop with an error.

- **Sound field**: loudness level is defined by the frontal tone, so the same table converts loudness computed for any sound field, free-frontal or diffuse, and any loudness value: time-dependent or single value, per ear or combined binaural. For a diotic signal, the binaural loudness of ECMA-418-2 (Equation 118) equals the loudness of each ear, so the frontal tone maps onto the same table in both cases.

# 3. Checks

| check | what it verifies | tolerance |
| --- | --- | --- |
| 1. calibration | N = 1 sone_HMS at 40 dB SPL, the reference point of the model | 0.25 % |
| 2. monotonicity | N increases strictly with level, so the relation can be inverted | - |
| 3. tone duration | a 1-s tone gives the same loudness level as the 2-s tone of the table, so the table is computed in the stationary range (a 0.5-s tone is shown for information) | 0.05 phon |
| 4. lookup table | `shmLoudnessLevelTable` reproduces the loudness computed by the script | 0.05 phon |
| 5. interpolation | `shmSone2Phon` returns the level of tones halfway between the points of the table, where the interpolation error is largest | 0.1 phon |
| 6. round trip | `shmPhon2Sone(shmSone2Phon(N))` returns N | 1e-9 (relative) |

The tolerance of checks 3 and 4 is half the resolution of 0.1 phon to which loudness level is normally reported. Check 5 uses that resolution itself: the interpolation error must stay below it.

All six checks pass:

- **Calibration**: N(40 dB SPL) = 0.99996 sone_HMS.

- **Monotonicity**: N increases strictly from 0.0067 sone_HMS at -2.5 dB SPL to 144 sone_HMS at 130 dB SPL.

- **Tone duration**: 1-s and 2-s tones differ by at most 0.009 phon (at 120 dB SPL), so 2 s is long enough. A 0.5-s tone, as used in [1_equal_loudness_level_contours](../1_equal_loudness_level_contours), differs by less than 0.012 phon up to 80 dB SPL, but by 0.041 phon at 100 dB SPL and 0.055 phon at 120 dB SPL. After the 304 ms of `time_skip`, such a tone leaves only about 0.2 s for the power average, which is not yet stationary at high levels. This is how the model averages short sounds, not an error of the conversion, and it is negligible for the contours, whose deviations are judged in dB.

- **Lookup table**: identical to the calculation at all 67 levels.

- **Interpolation**: largest error 0.090 phon, at 11.25 dB SPL, halfway between the table points at 10 and 12.5 dB SPL, where the relation bends most. In loudness, `shmPhon2Sone` deviates by at most 1.2 % at the same levels.

- **Round trip**: largest relative error 1.1e-15.

# 4. What this means for users

**Do not convert sone_HMS with the ISO 532-1 formula.** The figure shows the error made by applying `sone2phon_local` to the loudness of the 1-kHz tone: from +8.9 phon at 0 dB SPL to -18.3 phon at 130 dB SPL.

| Error of the ISO 532-1 formula applied to sone_HMS |
| -------------- |
| ![](figs/Loudness_ECMA418_2_ISO_formula_error.png) |

**phon_HMS and phon of ISO 532-1 are different scales.** Both are anchored to the same 1-kHz tone, so the two models agree on the loudness level of that tone. For any other sound they give different loudness levels, because they model loudness differently. Loudness level makes loudness comparable with level-based metrics (dB, EPNdB) and between models, but only when each model is converted with its own relation.

**Averaging in sone and averaging in phon_HMS give different results.** Within the ECMA-418-2 model, there are two ways to obtain one loudness level from the time-dependent loudness, both in phon_HMS:

- convert the single value of the standard, the power average N = (mean N(l)^(1/log10 2))^(log10 2) (Section 8.1.4 of [1]), with `shmSone2Phon`. This is the approach defined by ECMA-418-2;
- convert every time step with `shmSone2Phon` and take the energy mean of the loudness levels, 10 log10(mean 10^(L_N(l)/10)). This is not the approach defined by ECMA-418-2, but the averaging used for LLP in [6].

<!-- The two agree only where loudness doubles every 10 phon: then 10^(L_N/10) is proportional to N^(1/log10 2), whose exponent is that of the power average. This holds for ISO 532-1 above 40 phon (Formula (2)), where both ways give the same loudness level. The ECMA-418-2 model needs 12 to 15 phon per doubling, so they differ. For two segments of equal duration at 2 and 20 sone_HMS (53.0 and 98.7 phon_HMS), the power average is 16.2 sone_HMS, or 95.0 phon_HMS, while the energy mean of the two loudness levels is 95.7 phon_HMS. The first is the single value of the standard expressed as a loudness level, and is what SQAT reports. The second is an LLP-like quantity of the ECMA-418-2 model, which no standard defines; the two should not be confused.

**ISO 532-1 computed and formula.** The 1-kHz tone computed with `Loudness_ISO532_1` (circles in the first figure) follows Formulae (1)-(3) closely but not exactly, because the formulae approximate the Zwicker model. Expressed as loudness level, the computed tone lies 0.4 to 0.6 phon below the formulae between 10 and 30 phon, within 0.3 phon between 50 and 110 phon, and 0.7 phon above them at 120 phon. At 130 phon it departs clearly: 654 sone instead of 512 sone, or 3.5 phon. SQAT keeps the formulae for ISO 532-1, as that standard prescribes. -->

# How to use this code

The test signals are generated in the code, so no extra steps are required. The table used by `shmSone2Phon` and `shmPhon2Sone` is shipped with SQAT in `shmLoudnessLevelTable.m`, and users do not need to run this script to convert loudness. The script shows how the table is obtained and verifies it: checks 4 and 5 compare it with the loudness computed in the run.

The first run computes the loudness of all tones and stores it in `figs/loudness_1kHz_tone.mat` (not tracked in the repository). On later runs, the script asks whether to load these results or compute them again. Set `save_figs = 1` to save the figures.

The table needs to be regenerated only if a change to `Loudness_ECMA418_2` alters the loudness of the 1-kHz tone, which check 4 detects. Then set `bPrintTable = 1`, paste the printed table into `shmLoudnessLevelTable.m`, and run the script again.

# References
[1] Ecma International. (2025). Psychoacoustic metrics for ITT equipment - Part 2 (methods for describing human perception based on the Sottek Hearing Model) (Standard No. 418-2, 4th Edition/June 2025). [(link)](https://ecma-international.org/wp-content/uploads/ECMA-418-2_4th_edition_june_2025.pdf)

[2] International Organization for Standardization. (2017). Acoustics - Methods for calculating loudness - Part 1: Zwicker method (ISO Standard No. 532-1).

[3] Lotinga, M. J. B., Ramos-Romero, C., Green, M. C., & Torija, A. J. (2026). Quasi-psychoacoustic metrics for sound quality analysis of low-resolution data. JASA Express Letters, 6, 074405. DOI: [10.1121/10.0044476](https://doi.org/10.1121/10.0044476)

[4] International Organization for Standardization. (2023). Acoustics - Normal equal-loudness-level contours (ISO Standard No. 226).

[5] Sottek, R., et al. (2023). Modeling the ISO 226:2023 equal-loudness-level contours by standardized loudness methods. Forum Acusticum 2023. DOI: [10.61782/fa.2023.0585](https://doi.org/10.61782/fa.2023.0585)

[6] Schlittenlacher, J., Hashimoto, T., Kuwano, S., & Namba, S. (2017). Overall judgment of loudness of time-varying sounds. The Journal of the Acoustical Society of America, 142(4), 1841-1847. DOI: [10.1121/1.5003797](https://doi.org/10.1121/1.5003797)

[7] Lotinga, M. J. B., et al. RefMap psychoacoustics (code repository). [(link)](https://github.com/acoustics-code-salford/refmap-psychoacoustics)

# Log
- Created by Gil Felix Greco (22.12.2026)
- AI disclosure: development of the codes and of this README assisted by Claude Opus 5.5 (Anthropic). All codes were verified by the authors.
