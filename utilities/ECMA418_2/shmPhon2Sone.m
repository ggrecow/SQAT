function sone = shmPhon2Sone(phon)
% sone = shmPhon2Sone(phon)
%
% Returns loudness values, in sone_HMS, according to ECMA-418-2:2025 
% (Sottek Hearing Model) of loudness level values (phon_HMS). Inverse of
% shmSone2Phon.m (same table and interpolation, see there for the
% derivation).
%
% Inputs
% ------
% phon : array of any size
%   loudness level (phon_HMS)
%
% Returns
% -------
% sone : array, size of phon
%   loudness (sone_HMS); NaN outside the table (0 to 130 phon_HMS), which
%   is not extrapolated
%
% Assumptions
% -----------
% The input loudness levels must be based on the ECMA-418-2:2025 model, 
% in phon_HMS (see <Loudness_ECMA418_2.m> and <shmSone2Phon.m>). 
% Values floored by shmSone2Phon.m (lowest level of the table) return the
% lowest loudness of the table, not the original value.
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

sone = nan(size(phon));

idx = phon >= LpTable(1) & phon <= LpTable(end);
sone(idx) = 2.^interp1(LpTable, log2(NTable), phon(idx), 'pchip');

end
