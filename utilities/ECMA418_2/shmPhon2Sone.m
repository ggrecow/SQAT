function sone = shmPhon2Sone(phon)
% sone = shmPhon2Sone(phon)
%
% Returns the sensory loudness value(s) in sone corresponding with loudness
% level(s) in phon, according to the Sottek Hearing Model as defined in
% ECMA-418-2:2025.
%
% Inputs
% ------
% phon : float or array of floats
%   Loudness level(s) determined using Sottek's Hearing Model.
%
% Returns
% -------
% 
% sone: float or array of floats
%   Loudness value(s), corresponding with input phon.
%
% Assumptions
% -----------
% The input phon level(s) represents loudness levels according to the
% Sottek Hearing Model. The output sone is returned based on linear
% interpolation between phon-to-sone values calculated at discrete
% free-field sound pressure levels. Values outside the discrete range are
% extrapolated.
%
% Requirements
% ------------
% shmLoudnessLevelTable.m
%
% Ownership and Quality Assurance
% -------------------------------
% Author: Mike JB Lotinga (m.j.lotinga@edu.salford.ac.uk)
% Institution: University of Salford
%
% Date created: 08/12/2025
% Date last modified: 18/03/2026
% MATLAB version: 2023b
%
% Copyright statement: This file and code is part of work undertaken within
% the RefMap project (www.refmap.eu), and is subject to GPL-3.0 license,
% as detailed in the original code repository
% (https://github.com/acoustics-code-salford/refmap-psychoacoustics). 
% See also <licenses/gpl-3.0.txt> file in the SQAT repository root.
%
% Modified by Gil Felix Greco (Technische Universität Braunschweig),
% 17/12/2026: lookup table moved to shmLoudnessLevelTable.m, shared by
% shmSone2Phon and shmPhon2Sone, with values computed in SQAT on the same
% grid (within 0.05 % of the original values in loudness).
% AI disclosure: modification developed with assistance from Claude
% Opus 5.5 (Anthropic) and verified by the author.
%
% As per the licensing information, please be aware that this code is
% WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
%
% Checked by:
% Date last checked:
%
%% Arguments validation
    arguments (Input)
        phon (:, :) double {mustBeInRange(phon, -4.3, 136.09)}
    end

%% Load lookup table
[phonRange, soneRange] = shmLoudnessLevelTable;  % lookup table (shared)

if ismatrix(phon)  % flatten matrix to vector
    soneReshape = true;
    phonSize = size(phon);
    phon = phon(:);
end

sone = interp1(phonRange, soneRange, phon, 'linear', 'extrap');

if soneReshape  % reshape matrix to vector
    sone = reshape(sone, phonSize);
end

end
