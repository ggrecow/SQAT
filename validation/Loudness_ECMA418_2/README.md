# Loudness model according to ECMA-418-2:2025: verification of the implementation in SQAT

In SQAT, an implementation of the loudness model according to ECMA-418-2:2025 [1] is provided. The implementation was developed within the RefMap project (www.refmap.eu), and is subject to GPL-3.0 license as detailed in the original code repository [(link)](https://github.com/acoustics-code-salford/refmap-psychoacoustics). The original implementation, called `acousticSHMLoudness.m` was ported into SQAT, where it is renamed according to the SQAT convention as `Loudness_ECMA418_2.m` (see code [here](../../psychoacoustic_metrics/Loudness_ECMA418_2/Loudness_ECMA418_2.m)). The following verification studies are available for this implementation:

- [Equal-loudness-contours](1_equal_loudness_level_contours)
- [Comparison with commercial software](2_Loudness_ECMA418_2_software_comparison)

ECMA-418-2:2025 defines no conversion from loudness (sone_HMS) to loudness level. SQAT uses the conversion of the RefMap repository, based on the definition of loudness level as the level of the 1-kHz tone that the model predicts to be equally loud. The following validation explains it and verifies it:

- [Loudness level (phon_HMS)](3_loudness_level_sone_to_phon)

# References
[1] Ecma International. (2025). Psychoacoustic metrics for ITT equipment - Part 2 (methods for describing human perception based on the Sottek Hearing Model) (Standard No. 418-2, 4th Edition/June 2025). [(link)](https://ecma-international.org/wp-content/uploads/ECMA-418-2_4th_edition_june_2025.pdf) (last viewed November 16, 2025)

