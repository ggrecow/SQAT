% Script Loudness_ECMA418_2_sone_to_phon
%
% - Derivation and verification of the conversion between loudness
%   according to ECMA-418-2:2025 (sone_HMS) and loudness level (phon_HMS)
%   used in SQAT: shmSone2Phon, shmPhon2Sone and the table they share,
%   shmLoudnessLevelTable (folder utilities/ECMA418_2).
%
% - Loudness is computed using:
%   OUT = Loudness_ECMA418_2(insig, fs, fieldtype, time_skip, show)
%   OUT = Loudness_ISO532_1(insig, fs, field, method, time_skip, show)
%   type <help Loudness_ECMA418_2> and <help Loudness_ISO532_1> for more info
%
% - Problem. ECMA-418-2:2025 gives loudness in sone_HMS and defines no
%   conversion to loudness level. ISO 532-1:2017 does (Formulae (1)-(3):
%   loudness doubles every 10 phon above 40 phon), but that relation belongs
%   to the Zwicker model. Applied to sone_HMS, it underestimates the loudness
%   level of a 100-dB 1-kHz tone by about 16 phon.
%
% - Reference. Loudness level is defined by a matching (ISO 226:2023, 3.3;
%   ISO 532-1:2017, 3.16-3.17): the loudness level of a sound is the sound
%   pressure level of a frontally incident 1-kHz plane wave that is as loud.
%   Applied to a loudness model, the loudness level of a value N is the
%   level of the 1-kHz tone that the SAME model predicts to have loudness N.
%
%   This script computes the loudness of 1-kHz tones from 0 to 130 dB SPL
%   with Loudness_ECMA418_2, which gives the relation N(L_N) of the model
%   point by point. No value is taken from outside the model.
%
% - Checks, each with a PASS or FAIL verdict:
%     1) calibration: N = 1 sone_HMS at 40 dB SPL
%     2) monotonicity: N increases strictly with level, so that the
%        relation can be inverted
%     3) tone duration: the 2-s tone of the table is stationary, i.e. a
%        1-s tone gives the same loudness level (a 0.5-s tone is shown
%        for information)
%     4) embedded table: shmLoudnessLevelTable reproduces this calculation
%     5) interpolation: shmSone2Phon reproduces the loudness level of tones
%        at levels between the points of the table
%     6) round trip: shmPhon2Sone(shmSone2Phon(N)) = N
%   Checks 3 to 5 use a tolerance of 0.05 phon, half the resolution of
%   0.1 phon to which loudness level is normally reported.
%
% - Scope. The conversion reproduces the model at 1 kHz by construction.
%   It does not verify the loudness that the model gives for other sounds,
%   which is the subject of the other validations in this folder (e.g.
%   1_equal_loudness_level_contours).
%
% - The loudness of the 1-kHz tone according to ISO 532-1:2017 is also
%   computed, to compare the two models and to show how closely the Zwicker
%   model follows Formulae (1)-(3) of its own standard.
%
% - All signals are generated within this code. Results are stored in
%   figs/loudness_1kHz_tone.mat.
%
% - After the table is regenerated (bPrintTable = 1, paste the printed
%   table into shmLoudnessLevelTable.m), run the script again: checks 4
%   and 5 are meaningful only for a table computed with the same code.
%
% Author: Gil Felix Greco, Braunschweig 14.12.2026
%
% AI disclosure: developed in December 2026 with assistance from Claude
% Opus 5.5 (Anthropic). All codes were verified by the authors.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright statement: This file is part of the SQAT toolbox and is subject
% to the GPL-3.0 license, as detailed in <licenses/gpl-3.0.txt> in the SQAT
% repository root. Some files in SQAT carry a different license, always
% stated in their own header; where this file depends on them, the combined
% work remains governed by the GPL-3.0.
%
% As per the licensing information, this file is provided "as is", WITHOUT
% WARRANTY OF ANY KIND, express or implied, including but not limited to the
% warranties of MERCHANTABILITY and FITNESS FOR A PARTICULAR PURPOSE.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; clear all; close all;

save_figs   = 0; % save figures flag
bPrintTable = 0; % print the table for shmLoudnessLevelTable.m

%% Parameters
%
% The reference sound of loudness level is a frontally incident 1-kHz
% tone, so every loudness computed here is that of a 1-kHz tone in a
% free-frontal field. Its sound pressure level Lp (dB SPL) is, by
% definition, its loudness level L_N (phon). Three sets of levels are used:
% the points of the table (Lp_vec), levels halfway between those points to
% test the interpolation (Lp_off), and a coarse set to test the effect of
% the tone duration (Lp_check).

fc        = 1000;            % tone frequency, Hz
fs        = 48000;           % sampling frequency, Hz
duration  = 2;               % tone duration, s
time_skip = 304e-3;          % s, ECMA-418-2:2025 Section 8.1.4 (also used for ISO 532-1)

Lp_vec    = (0:1:130)';      % dB SPL = loudness level (phon): points of the table
Lp_off    = (0.5:2:129.5)';  % dB SPL, between the points of the table (check 5)

durations_check = [0.5 1 2]; % s, tone durations computed for check 3
duration_conv   = 1;           % s, shortest duration tested in check 3 (shorter ones: information only)
Lp_check        = (0:20:120)'; % dB SPL, levels of check 3

tol_cal  = 0.25/100;         % relative tolerance of check 1
tol_phon = 0.05;             % phon, tolerance of checks 3 to 5 (half of 0.1 phon)
tol_rt   = 1e-9;             % relative tolerance of check 6 (numerical precision)

%% Path settings
%
% Figures and the results file are stored in the subfolder figs of this
% script. Computing the loudness of all tones takes a while, so the results
% are saved once and can be loaded on later runs.

dir_out = [fileparts(mfilename('fullpath')) filesep]; % folder of this script
figures_dir = [dir_out 'figs' filesep];                % folder for figures and results

if ~exist(figures_dir,'dir')
    mkdir(figures_dir);
end

fname_res_full = [figures_dir 'loudness_1kHz_tone.mat']; % results file

bCalculation = ~exist(fname_res_full,'file'); % compute if no results are stored

if bCalculation == 0
    fprintf('%s.m: Results file found on disk, confirm that you want to load those prestored\n', mfilename);
    fprintf('\t results or whether you want to re-run the calculations.\n');
    bCalculation = input('Enter your choice (1=re-run; 0=read stored results): ');
end

%% Loudness of the 1-kHz tone
%
% Loudness of the 1-kHz tone at every level of the three sets above. Each
% pair (Lp, N) obtained with Loudness_ECMA418_2 is a point of the relation
% between loudness and loudness level of the model, and the points at
% Lp_vec form the table of shmLoudnessLevelTable. The single value is the
% power average of the time-dependent loudness after time_skip (ECMA-418-2
% Section 8.1.4); for a stationary tone it equals the time-dependent
% loudness once the filters have settled. The ISO 532-1 loudness of the
% same tones is computed only for comparison.

if bCalculation

    % --- points of the table: ECMA-418-2 and ISO 532-1
    N_ecma = zeros(size(Lp_vec)); % sone_HMS
    N_iso  = zeros(size(Lp_vec)); % sone

    for i = 1:length(Lp_vec)
        fprintf('%6.1f dB SPL\n', Lp_vec(i));
        tone = il_generate_pure_tone(fc, Lp_vec(i), duration, fs); % 1-kHz tone at Lp_vec(i)

        OUT = Loudness_ECMA418_2(tone.signal, fs, 'free-frontal', time_skip, false);
        N_ecma(i) = OUT.loudnessPowAvg; % single value (power average), sone_HMS

        OUT = Loudness_ISO532_1(tone.signal, fs, 0, 1, time_skip, false); % free field, stationary
        N_iso(i) = OUT.Loudness; % stationary loudness, sone
    end

    % --- between the points of the table (check 5): ECMA-418-2 only
    N_off = zeros(size(Lp_off)); % sone_HMS

    for i = 1:length(Lp_off)
        fprintf('%6.1f dB SPL (check 5)\n', Lp_off(i));
        tone = il_generate_pure_tone(fc, Lp_off(i), duration, fs);
        OUT = Loudness_ECMA418_2(tone.signal, fs, 'free-frontal', time_skip, false);
        N_off(i) = OUT.loudnessPowAvg;
    end

    % --- tone durations (check 3): rows are levels, columns are durations
    N_dur = zeros(length(Lp_check), length(durations_check)); % sone_HMS

    for i = 1:length(Lp_check)
        for j = 1:length(durations_check)
            fprintf('%6.1f dB SPL, %g s (check 3)\n', Lp_check(i), durations_check(j));
            tone = il_generate_pure_tone(fc, Lp_check(i), durations_check(j), fs);
            OUT = Loudness_ECMA418_2(tone.signal, fs, 'free-frontal', time_skip, false);
            N_dur(i,j) = OUT.loudnessPowAvg;
        end
    end

    save(fname_res_full, 'Lp_vec', 'N_ecma', 'N_iso', 'Lp_off', 'N_off', ...
        'Lp_check', 'durations_check', 'N_dur', 'fc', 'duration', 'fs', 'time_skip');
else
    load(fname_res_full);
end

%% The relation between loudness and loudness level of both models
%
% Prints, every 10 phon, the loudness of the 1-kHz tone according to both
% models, together with two quantities that show why the ISO 532-1
% conversion cannot be applied to sone_HMS:
%  - phon per doubling: the local slope of loudness level against log2(N),
%    i.e. how many phon are needed to double the loudness. ISO 532-1
%    Formula (2) fixes it at 10 phon above 40 phon; the ECMA-418-2 model
%    needs more.
%  - ISO formula error: the loudness level obtained by converting sone_HMS
%    with the ISO 532-1 formula (sone2phon_local), minus the true loudness
%    level of the tone (its level Lp).
% For ISO 532-1, the computed loudness of the tone is printed next to the
% value of Formulae (1)-(3), to show how closely the Zwicker model follows
% the formulae of its own standard.

% local number of phon per doubling of loudness, d(L_N)/d(log2 N),
% by central differences (one-sided at the ends of the range)
ppd_ecma = 1./gradient(log2(N_ecma), Lp_vec);
ppd_iso  = 1./gradient(log2(N_iso), Lp_vec);  % Inf or NaN where N = 0

% loudness level obtained by applying the ISO 532-1 formula to sone_HMS (wrong)
LN_iso_formula_on_ecma = sone2phon_local(N_ecma);

L_print = (0:10:130)';                                  % levels printed on screen
idx_print = arrayfun(@(L) find(Lp_vec == L), L_print);  % their indices in Lp_vec

sep = repmat('=',1,96); % separator line
fprintf('\n%s\n', sep);
fprintf('Loudness of a 1-kHz tone (free-frontal field, %g s): ECMA-418-2:2025 and ISO 532-1:2017\n', duration);
fprintf('%s\n', sep);
fprintf('%8s | %12s %10s %18s | %12s %12s %10s\n', 'L_N', 'N', 'phon per', 'ISO formula', 'N', 'N', 'phon per');
fprintf('%8s | %12s %10s %18s | %12s %12s %10s\n', '(phon)', '(sone_HMS)', 'doubling', 'error (phon)', 'computed', 'Formulae', 'doubling');
fprintf('%8s | %-42s | %-36s\n', '', 'ECMA-418-2:2025', 'ISO 532-1:2017');
fprintf('%s\n', repmat('-',1,96));

for k = idx_print'
    fprintf('%8g | %12.4f %10.1f %18.1f | %12.4f %12.4f %10.1f\n', Lp_vec(k), N_ecma(k), ppd_ecma(k), ...
        LN_iso_formula_on_ecma(k) - Lp_vec(k), N_iso(k), phon2sone_local(Lp_vec(k)), ppd_iso(k));
end

fprintf('%s\n', sep);
fprintf('phon per doubling: local slope d(L_N)/d(log2 N)\n');
fprintf('ISO formula error: sone2phon_local(N_HMS) - L_N, the error made by converting sone_HMS with the\n');
fprintf('ISO 532-1 formula (it must not be used, see README)\n');

%% Check 1: calibration
%
% ECMA-418-2 calibrates the model so that a 1-kHz tone at 40 dB SPL has a
% loudness of 1 sone_HMS. This is the anchor that the model shares with
% ISO 532-1 (1 sone = 40 phon): if it fails, the whole table is shifted.

fprintf('\n%s\nChecks\n%s\n', sep, sep);
ok = false(1, 6); % verdict of each check

idx40 = find(Lp_vec == 40);       % index of the 40-dB tone
dev_cal = N_ecma(idx40) - 1;      % deviation from 1 sone_HMS
ok(1) = abs(dev_cal) <= tol_cal;

il_verdict(ok(1), sprintf('1) calibration: N(40 dB SPL) = %.6f sone_HMS (reference 1, tolerance %.2f %%)', ...
    N_ecma(idx40), 100*tol_cal));

%% Check 2: monotonicity
%
% The conversion maps each loudness to exactly one loudness level, which is
% possible only if loudness increases strictly with level over the whole
% table (and is above zero, so that log2(N) exists).

ok(2) = all(diff(N_ecma) > 0) && all(N_ecma > 0);

il_verdict(ok(2), sprintf('2) monotonicity: N increases strictly from %.4g sone_HMS (%g dB) to %.4g sone_HMS (%g dB)', ...
    N_ecma(1), Lp_vec(1), N_ecma(end), Lp_vec(end)));

%% Check 3: tone duration
%
% The table is computed with 2-s tones. For a stationary tone, the
% power-averaged loudness after time_skip should not depend on the tone
% duration once the tone is long enough. This check compares the loudness
% level of 1-s and 2-s tones, level by level: if they agree, the 2-s tone
% is in the stationary range and the table does not depend on the duration
% chosen. The 0.5-s tone (used in 1_equal_loudness_level_contours) leaves
% only about 0.2 s after time_skip; its deviation is printed for
% information but not tested, because it reflects how the model averages
% short sounds, not an error of the conversion (see README).

[~, j_ref] = min(abs(durations_check - duration));               % column of the table duration (2 s)
dL_dur = shmSone2Phon(N_dur) - shmSone2Phon(N_dur(:, j_ref));    % difference in loudness level, phon
j_conv = find(durations_check >= duration_conv & (1:length(durations_check)) ~= j_ref); % durations tested
j_info = find(durations_check <  duration_conv);                                         % durations shown only

dL_conv = max(max(abs(dL_dur(:, j_conv))));                      % largest difference, tested durations
ok(3) = dL_conv <= tol_phon;

il_verdict(ok(3), sprintf('3) tone duration (%s s vs %g s): max |dL_N| = %.4f phon (tolerance %.2f phon)', ...
    il_list(durations_check(j_conv)), duration, dL_conv, tol_phon));

if ~isempty(j_info)
    fprintf('      for information, %s s vs %g s: max |dL_N| = %.4f phon (not tested)\n', ...
        il_list(durations_check(j_info)), duration, max(max(abs(dL_dur(:, j_info)))));
end

% print the loudness of each duration and its difference from the table duration
j_dev = setdiff(1:length(durations_check), j_ref);               % durations compared with 2 s
hdrN  = arrayfun(@(d) sprintf('N(%g s)', d), durations_check, 'UniformOutput', false);
hdrdL = arrayfun(@(d) sprintf('dL_N(%g s)', d), durations_check(j_dev), 'UniformOutput', false);
fprintf('   %12s', 'Lp (dB SPL)'); fprintf('%12s', hdrN{:}); fprintf('%14s', hdrdL{:}); fprintf('\n');

for i = 1:length(Lp_check)
    fprintf('   %12g', Lp_check(i)); fprintf('%12.5f', N_dur(i,:)); fprintf('%14.4f', dL_dur(i, j_dev)); fprintf('\n');
end

fprintf('   (N in sone_HMS; dL_N in phon, relative to the %g-s tone)\n', duration);

%% Check 4: embedded table
%
% shmLoudnessLevelTable holds a copy of N_ecma, pasted from a previous run
% of this script (bPrintTable = 1). This check converts the loudness
% computed now with shmSone2Phon and compares it with the level of the
% tone. At the points of the table the interpolation plays no role, so any
% error means that the embedded table no longer matches the model (e.g.
% after a change in Loudness_ECMA418_2) and must be regenerated. Levels of
% this run outside the embedded table are reported, not tested.

[LpTable, NTable] = shmLoudnessLevelTable;                    % embedded table
in_tab  = Lp_vec >= LpTable(1) & Lp_vec <= LpTable(end);      % levels covered by the table
err_tab = shmSone2Phon(N_ecma(in_tab)) - Lp_vec(in_tab);      % error of the conversion, phon
ok(4) = max(abs(err_tab)) <= tol_phon;

il_verdict(ok(4), sprintf('4) embedded table (%g to %g phon): max |error| = %.4f phon at %d levels (tolerance %.2f phon)', ...
    LpTable(1), LpTable(end), max(abs(err_tab)), sum(in_tab), tol_phon));

if any(~in_tab)
    fprintf('   %d levels of this calculation are outside the embedded table: regenerate it (bPrintTable = 1).\n', sum(~in_tab));
end

%% Check 5: interpolation between the points of the table
%
% Between its points, shmSone2Phon interpolates the loudness level as a
% function of log2(N) (pchip). This check uses tones at levels halfway
% between the points of the table (0.5, 2.5, ... dB SPL), whose loudness
% level is known (their level), and measures how far the interpolated
% value is from it. This is the actual accuracy of the conversion for
% loudness values that are not in the table, which is the general case.

in_off  = Lp_off >= LpTable(1) & Lp_off <= LpTable(end);      % levels covered by the table
err_off = shmSone2Phon(N_off(in_off)) - Lp_off(in_off);       % interpolation error, phon
[err_max, i_max] = max(abs(err_off));                         % largest error and its position
Lp_in = Lp_off(in_off);                                       % levels tested
ok(5) = err_max <= tol_phon;

il_verdict(ok(5), sprintf('5) interpolation: max |error| = %.4f phon at %g dB, %d levels (tolerance %.2f phon)', ...
    err_max, Lp_in(i_max), sum(in_off), tol_phon));

%% Check 6: round trip
%
% shmPhon2Sone is the inverse of shmSone2Phon: both use the same table and
% the same interpolation, with the axes swapped. Converting the loudness of
% the table to loudness level and back must return the same loudness, up
% to numerical precision. A larger error means that the two functions do
% not use the same table or interpolation.

rt = shmPhon2Sone(shmSone2Phon(NTable))./NTable - 1;   % relative error of the round trip
ok(6) = max(abs(rt)) <= tol_rt;

il_verdict(ok(6), sprintf('6) round trip: max |relative error| = %.1e (tolerance %.0e)', max(abs(rt)), tol_rt));

fprintf('%s\n\n', sep);

%% Figure 1: loudness versus loudness level 
%
% Loudness of the 1-kHz tone against its loudness level for both models,
% on a logarithmic loudness axis. Markers are computed loudness values,
% shown every 5 phon, which is enough to show the agreement. Lines are the
% conversion of each model: Formulae (1)-(3) for ISO 532-1 (a straight line
% above 40 phon, 10 phon per doubling) and the lookup table (shmPhon2Sone)
% for ECMA-418-2. Both models pass through 1 sone at 40 phon and diverge
% away from it.

L_plot  = (0:0.25:130)';             % loudness levels of the conversion lines, phon
idx_mk  = mod(Lp_vec, 5) == 0;       % markers every 5 phon (the table has 1-phon steps)
idx_iso = idx_mk & N_iso > 0;        % ISO 532-1 loudness is zero for the quietest tones (not drawn on a log axis)

N_iso_formula = phon2sone_local(L_plot);    % ISO 532-1, Formulae (1)-(3)
N_iso_formula(N_iso_formula <= 0) = NaN;    % not drawn on a log axis (Formula (3) gives N <= 0 below about 3 phon)

col_iso  = [0.6 0.6 0.6];            % colour of ISO 532-1 (grey), also used in Figures 2 and 3
col_ecma = [0 0 0];                  % colour of ECMA-418-2 (black)

h = figure('Name', 'Loudness versus loudness level, 1-kHz tone');
set(h,'Units','Inches');
pos = get(h,'Position');
set(h,'PaperPositionMode','Auto','PaperUnits','Inches','PaperSize',[pos(3), pos(4)])

semilogy(Lp_vec(idx_iso), N_iso(idx_iso), 'o', 'Color', col_iso, 'MarkerSize', 7, 'LineWidth', 1); hold on; % ISO 532-1, computed
semilogy(L_plot, N_iso_formula, '-', 'Color', col_iso, 'LineWidth', 1.5);                                   % ISO 532-1, Formulae (1)-(3)
semilogy(Lp_vec(idx_mk), N_ecma(idx_mk), 's', 'Color', col_ecma, 'MarkerSize', 6, 'LineWidth', 1);         % ECMA-418-2, computed
semilogy(L_plot, shmPhon2Sone(L_plot), '-', 'Color', col_ecma, 'LineWidth', 1.5);                           % ECMA-418-2, lookup table

xlabel('Loudness level $L_{\mathrm{N}}$ (phon)', 'Interpreter', 'Latex');
ylabel('Loudness $N$ (sone)', 'Interpreter', 'Latex');
xlim([0 130]); ylim([1e-2 1e3]);

legend({'ISO 532-1, 1-kHz tone', 'ISO 532-1, Formulae (1)-(3)', ...
        'ECMA-418-2, 1-kHz tone', 'ECMA-418-2, lookup table'}, ...
        'Location', 'SE', 'Interpreter', 'Latex');

legend boxoff; grid on; box on;

set(gca, 'YMinorGrid', 'on', 'XMinorGrid', 'off');
set(gcf,'color','w');
set(gca, 'GridLineStyle', '-', 'MinorGridLineStyle', ':', 'FontName', 'Times New Roman', 'FontSize', 15)

if save_figs == 1
    il_save_fig(figures_dir, 'Loudness_ECMA418_2_sone_to_phon');
end

%% Figure 2: phon per doubling of loudness
%
% Local slope of Figure 1, d(L_N)/d(log2 N), for both models. The dashed
% line is the constant 10 phon per doubling that ISO 532-1 Formula (2)
% assumes above 40 phon. Where a curve lies above it, loudness grows more
% slowly with level than the ISO 532-1 formula assumes.

h = figure('Name', 'Phon per doubling of loudness, 1-kHz tone');
plot(Lp_vec, ppd_iso, '-', 'Color', col_iso, 'LineWidth', 1.5); hold on;  % ISO 532-1, computed tone
plot(Lp_vec, ppd_ecma, '-', 'Color', col_ecma, 'LineWidth', 1.5);          % ECMA-418-2, computed tone
plot([40 130], [10 10], '--', 'Color', col_iso, 'LineWidth', 1);           % ISO 532-1, Formula (2)

xlabel('Loudness level $L_{\mathrm{N}}$ (phon)', 'Interpreter', 'Latex');
ylabel('Phon per doubling of $N$', 'Interpreter', 'Latex');

legend({'ISO 532-1, 1-kHz tone', 'ECMA-418-2, 1-kHz tone', 'ISO 532-1, Formula (2)'}, ...
    'Location', 'SE', 'Interpreter', 'Latex');

legend boxoff; grid on; box on;

xlim([0 130]); ylim([0 20]);

set(gcf,'color','w');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 15)

if save_figs == 1
    il_save_fig(figures_dir, 'Loudness_ECMA418_2_phon_per_doubling');
end

%% Figure 3: error of the ISO 532-1 conversion applied to sone_HMS
%
% Error made by converting the ECMA-418-2 loudness of the 1-kHz tone with
% the ISO 532-1 formula (sone2phon_local), against the true loudness level
% of the tone. The error is zero only at 40 phon, the common calibration
% point; it is positive below and negative above.

h = figure('Name', 'Error of the ISO 532-1 conversion applied to sone_HMS');
plot(Lp_vec, LN_iso_formula_on_ecma - Lp_vec, '-', 'Color', col_ecma, 'LineWidth', 1.5); hold on; % error, phon
plot([0 130], [0 0], '--', 'Color', col_iso, 'LineWidth', 1);                                      % no error

xlabel('Loudness level $L_{\mathrm{N}}$ (phon$_{\mathrm{HMS}}$)', 'Interpreter', 'Latex');
ylabel('$L_{\mathrm{N}}$ from ISO 532-1 formula $- L_{\mathrm{N}}$ (phon)', 'Interpreter', 'Latex');

xlim([0 130]);
grid on; box on;

set(gcf,'color','w');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 15)

if save_figs == 1
    il_save_fig(figures_dir, 'Loudness_ECMA418_2_ISO_formula_error');
end

%% Print the table for shmLoudnessLevelTable.m
%
% With bPrintTable = 1, the levels and loudness values of this run are
% printed as MATLAB arrays, in the layout of shmLoudnessLevelTable.m, ready
% to be pasted there. Run the script again afterwards, so that checks 4
% and 5 test the new table.

if bPrintTable
    fprintf('\n%% --- table for shmLoudnessLevelTable.m (1-kHz tone, %g s, time_skip %g s)\n', duration, time_skip);
    il_print_table('LpTable', Lp_vec, '%g', 15);   % levels: integers, 15 per line
    il_print_table('NTable', N_ecma, '%.8g', 6);   % loudness: 8 significant digits, 6 per line
end

%% Verdict
%
% The script stops with an error if any check failed, so that a failure is
% not missed when the script is run as part of a batch.

if ~all(ok)
    error('%s: check(s) %s failed, see the screen output.', mfilename, num2str(find(~ok)));
end

%% function - get pure tone signal (as in 1_equal_loudness_level_contours)

function OUT = il_generate_pure_tone(fc, Lp, length, fs)
% Pure tone with frequency fc (Hz) and rms sound pressure level Lp (dB SPL), length (s), fs (Hz)
dt = 1/fs;                              % sampling interval, s
time = (0:dt:length)';                  % time vector, s
pref = 20e-6;                           % reference sound pressure, Pa
A = pref.*10.^(Lp/20).*sqrt(2);         % peak amplitude of a sine with rms level Lp, Pa
OUT.signal = A.*sin(2.*pi.*fc.*time);   % sound pressure, Pa
OUT.time = time;
end

%% function - print the verdict of a check

function il_verdict(ok, msg)
% Prints PASS (standard output) or FAIL (error output, shown in red) followed by msg
if ok
    fprintf('PASS  %s\n', msg);
else
    fprintf(2, 'FAIL  %s\n', msg);
end
end

%% function - list of numbers as text

function str = il_list(x)
% Returns the values of x as '0.5, 1, 2'
str = strjoin(arrayfun(@(v) sprintf('%g', v), x, 'UniformOutput', false), ', ');
end

%% function - save the current figure as png

function il_save_fig(figures_dir, figname_short)
% Saves the current figure as figures_dir/figname_short.png
figname_out = [figures_dir figname_short];
saveas(gcf, figname_out, 'png');
fprintf('\n%s: figure %s was saved on disk\n\t(full name: %s)\n', mfilename, figname_short, figname_out);
end

%% function - print a column vector as a MATLAB array, nPerLine values per line

function il_print_table(name, x, fmt, nPerLine)
% Prints "name = [ ... ]';" with the values of x in format fmt, nPerLine per line
fprintf('%s = [ ...\n', name);
n = numel(x);
for k = 1:nPerLine:n
    kk = k:min(k+nPerLine-1, n);                                                  % indices of this line
    s = strjoin(arrayfun(@(v) sprintf(fmt, v), x(kk), 'UniformOutput', false), ', ');
    if kk(end) < n
        fprintf('    %s, ...\n', s);  % line continues
    else
        fprintf('    %s ]'';\n', s);  % last line closes the array
    end
end
end
