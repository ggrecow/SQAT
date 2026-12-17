function phon = shmSone2Phon(sone)
% phon = shmSone2Phon(sone)
%
% Returns the loudness level (phon_HMS) of loudness values, in sone_HMS, 
% according to ECMA-418-2:2025 (Sottek Hearing Model).
%
% ECMA-418-2:2025 defines no such conversion. Here, the loudness level of a
% loudness N is the level of a frontally incident 1-kHz tone that the model
% predicts to have loudness N (definition of loudness level: ISO 226:2023,
% 3.3; ISO 532-1:2017, 3.17). The relation of the model is tabulated in
% shmLoudnessLevelTable.m and interpolated as loudness level versus log2(N)
% (pchip).
%
% The ISO 532-1 conversion (10 phon per doubling of loudness above 40 phon,
% sone2phon_local.m) does not hold for this model, which needs about 12 to
% 15 phon per doubling between 40 and 100 phon, and must not be applied to
% sone_HMS. phon_HMS is a label used in SQAT, not a unit defined by
% ECMA-418-2.
%
% Inputs
% ------
% sone : array of any size
%   loudness (sone_HMS)
%
% Returns
% -------
% phon : array, size of sone
%   loudness level (phon_HMS)
%   - below the table, including sone = 0: lowest level of the table
%     (0 phon_HMS). The model gives a loudness above zero for any sound
%     that is not digital silence (0.013 sone_HMS for a 0-dB tone), so
%     quiet passages and fades fall here as well as silence. The floor
%     keeps time-dependent loudness levels finite.
%   - above the table (130 phon_HMS), negative or NaN: NaN. The table is
%     not extrapolated.
%   See validation/Loudness_ECMA418_2/3_loudness_level_sone_to_phon/README.md

% Assumptions
% -----------
% The input loudness values must be based on the ECMA-418-2:2025 model, 
% in sone_HMS (see <Loudness_ECMA418_2.m>). 
% Loudness level is defined by the frontal tone, so the same table converts
% loudness computed for any sound field (free-frontal or diffuse), and any
% loudness value (time-dependent, power-averaged single value, per ear or
% combined binaural).
%
% Requirements
% ------------
% shmLoudnessLevelTable.m
%
% Ownership and Quality Assurance
% -------------------------------
% Author: Gil Felix Greco, 14.12.2026
% Institution: Technische Universität Braunschweig
%
% This function is part of SQAT and is not part of the original RefMap
% implementation of ECMA-418-2:2025. Derivation and verification:
% validation/Loudness_ECMA418_2/3_loudness_level_sone_to_phon.
%
% AI disclosure: developed in December 2026 with assistance from Claude
% Opus 5.5 (Anthropic). All codes were verified by the authors.
%
% Copyright statement: This file is part of the SQAT toolbox and is subject
% to the GPL-3.0 license, as detailed in <licenses/gpl-3.0.txt> in the SQAT
% repository root.
%
% As per the licensing information, this file is provided "as is", WITHOUT
% WARRANTY OF ANY KIND, express or implied, including but not limited to the
% warranties of MERCHANTABILITY and FITNESS FOR A PARTICULAR PURPOSE.
%
% Checked by:
% Date last checked:
%

[LpTable, NTable] = shmLoudnessLevelTable;

phon = nan(size(sone));

% below the table (quiet passages, silence): floor at the lowest level
idxLow = sone >= 0 & sone < NTable(1);
phon(idxLow) = LpTable(1);

% within the table
idx = sone >= NTable(1) & sone <= NTable(end);
phon(idx) = interp1(log2(NTable), LpTable, log2(sone(idx)), 'pchip');

end
