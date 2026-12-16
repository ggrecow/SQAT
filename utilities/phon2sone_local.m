function sone = phon2sone_local(phon)
% Converts loudness from phon to sone according to ISO 532-1:2017
%   phon >= 40 : Formula (1)
%   phon <  40 : Formula (3) solved for N (the standard gives only N to LN)
% Input: phon - Loudness level in phon
% Output: sone - Loudness in sone
%
% Author: Gil Felix Greco, 10.03.2025
% Author: Gil Felix Greco, 16.12.2026 - added the missing -0.0005 sone below
%   40 phon; levels below 2.8 phon (0 sone) now return 0 sone

    % check if phon is a column vector, and correct if its not
    if size(phon,2)>1
        phon = phon';
    end

    % initialize output vector
    sone = zeros(size(phon,1),1); % column vector [nTime,1]
    
    % get idx where phon >= 40
    idx = (phon>=40);

    % calculate sone values for phon >= 40
    sone(idx) =  2.^( 0.1.* ( phon(idx) - 40 ) );  

    % loudness level of 0 sone (~2.8 phon). At or below it, sone stays 0
    phon_min = 40 * 0.0005^0.35;

    % get idx where phon_min < phon < 40 (written so that NaN stays NaN)
    idx_low = ~idx & ~(phon<=phon_min);

    % calculate sone values for phon_min < phon < 40 (Formula (3) solved for N)
    sone(idx_low) = ( phon(idx_low) ./ 40 ).^(1/0.35) - 0.0005;

end