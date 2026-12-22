function [phonRange, soneRange] = shmLoudnessLevelTable
% [phonRange, soneRange] = shmLoudnessLevelTable
%
% Returns the lookup table relating loudness (sone) and loudness level
% (phon) according to the Sottek Hearing Model as defined in
% ECMA-418-2:2025. Used by shmSone2Phon.m and shmPhon2Sone.m.
%
% Inputs
% ------
% None
%
% Returns
% -------
%
% phonRange : column vector
%   Loudness level(s) (phon), i.e. the sound pressure levels (dB SPL) of
%   the 1-kHz tones.
%
% soneRange : column vector
%   Loudness (sone) of a frontally incident 1-kHz tone (free field) at each
%   level of phonRange, according to the Sottek Hearing Model.
%
% Assumptions
% -----------
% ECMA-418-2:2025 defines no conversion between loudness and loudness
% level. The table applies the definition of loudness level (ISO 226:2023,
% 3.3; ISO 532-1:2017, 3.17): the loudness level of a loudness N is the
% level of the 1-kHz tone that the model predicts to have loudness N.
%
% The loudness values are computed with Loudness_ECMA418_2 by the
% validation script validation/Loudness_ECMA418_2/
% 3_loudness_level_sone_to_phon/Loudness_ECMA418_2_sone_to_phon.m
% (bPrintTable = 1): free-frontal field, 2-s tones, power-averaged single
% value, time_skip = 304 ms. The levels at which they are computed are
% those of the RefMap table 
% (https://github.com/acoustics-code-salford/refmap-psychoacoustics - 
% commit c8eb101, 20/03/2026), as is the first
% row, -5 phon = 0 sone, which is assigned rather than computed so that
% the interpolation reaches 0 sone. In RefMap the table is written into
% shmSone2Phon.m and shmPhon2Sone.m themselves; SQAT keeps a single copy
% here. The computed values agree with the RefMap values within 0.05 % in
% loudness.
%
% Requirements
% ------------
% None
%
% Ownership and Quality Assurance
% -------------------------------
% Author: Gil Felix Greco, Braunschweig 17/12/2026
% Institution: Technische Universität Braunschweig
%
% Grid and first point of the table after the RefMap repository (Mike JB
% Lotinga, University of Salford).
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
%% Lookup table

phonRange = [-5; -2.5; -1; 0; 0.5; 1; 1.5; 2; 2.2; 3; 3.5; 4; 4.5; 5; 5.5;...
    6; 6.5; 7.5; 8.5; 10; 12.5; 15; 17.5; 20; 22.5; 25; 27.5; 30; 32.5; 35;...
    37.5; 40; 42.5; 45; 47.5; 50; 52.5; 55; 57.5; 60; 62.5; 65; 67.5; 70; 72.5;...
    75; 77.5; 80; 82.5; 85; 87.5; 90; 92.5; 95; 97.5; 100; 102.5; 105; 107.5; 110;...
    112.5; 115; 117.5; 120; 122.5; 125; 127.5; 130];

soneRange = [0; 0.00666415447690333; 0.0103530560092966;...
    0.0131721167594783; 0.0147009514735375; 0.0163147075289202;...
    0.0180176043360291; 0.0198139984232698; 0.0205597373974077;...
    0.0237053725694995; 0.0259695808343874; 0.0284816516056065;...
    0.0313126179321596; 0.034294475170537; 0.037433880259861;...
    0.0407376127687351; 0.0442125523245481; 0.0517039111812892;...
    0.0599639193739826; 0.0739165573784487; 0.102305212157924;...
    0.13796799045942; 0.182135363126829; 0.235160824186527;...
    0.296357078933045; 0.366095975271059; 0.444647373191075;...
    0.533046365793896; 0.630834849900064; 0.739599527916991;...
    0.861632566478403; 0.999961193188237; 1.15441758818185;...
    1.32569281070138; 1.51473465050213; 1.72340049021081;...
    1.95189208556518; 2.20298226233928; 2.48227285421162;...
    2.79347662808885; 3.14141633610625; 3.53645200050383;...
    3.98970101407474; 4.50479910957298; 5.09241482146635;...
    5.76531913306687; 6.53472828234182; 7.41938763329674;...
    8.43186489593717; 9.58780016703378; 10.916013035923;...
    12.441801853246; 14.2047260197518; 16.2531685899441;...
    18.6443165759703; 21.4577486061043; 24.7737330105481;...
    28.6984795925433; 33.3444747398642; 38.8507804408246;...
    45.3863964413475; 53.1496832652889; 62.4022880109532;...
    73.4616900463692; 86.693445713267; 102.554310506218;...
    121.590148981835; 144.444396203846];

end
