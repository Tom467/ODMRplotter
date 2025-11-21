%% plot_odmr_with_working_point.m
% Read an ODMR CSV and plot Demod X/Y, Amplitude and Phase.
% Detect and mark a working point (max slope dV/df) and annotate plots.
%
% CSV format:
%   col1: frequency (MHz)
%   col2: demod X (V)
%   col3: demod Y (V)

clear; close all; clc;

%% User settings
filename = 'odmr_data.csv';   % <-- change to your filename
doSmooth = true;              % smooth amplitude before derivative
smoothWindow = 11;            % odd integer (samples) for smoothing
method = 'auto_amp_max_slope';
% method choices:
%   'auto_amp_max_slope'  -> choose frequency of max |d(amplitude)/df|
%   'auto_phase_max_slope'-> choose frequency of max |d(phase)/df|
%   'user'                -> use user_freq (below)
user_freq = [];               % set if method = 'user' (MHz)
choose_positive_slope = false; % if true choose side with positive slope

%% Read data (robust)
try
    raw = readmatrix(filename);
catch
    T = readtable(filename,'PreserveVariableNames',true);
    raw = table2array(T);
end

% Remove any leading rows with NaNs in col1
if any(isnan(raw(:,1)))
    raw = raw(~isnan(raw(:,1)),:);
end

if size(raw,2) < 3
    error('CSV must contain at least 3 columns: freq (MHz), demodX (V), demodY (V).');
end

% Extract
freqMHz = raw(:,1);
demodX  = raw(:,2);
demodY  = raw(:,3);

% Sort by frequency if not already monotonic
[freqMHz, sortIdx] = sort(freqMHz);
demodX = demodX(sortIdx);
demodY = demodY(sortIdx);

% Remove duplicate frequencies
[freqMHz, ia] = unique(freqMHz);
demodX = demodX(ia);
demodY = demodY(ia);

%% Amplitude and phase
amplitude = sqrt(demodX.^2 + demodY.^2);
phase_rad = atan2(demodY, demodX);
phase_deg = phase_rad * (180/pi);

%% Optional smoothing of amplitude/phase before derivative
if doSmooth
    if mod(smoothWindow,2)==0
        smoothWindow = smoothWindow + 1;
    end
    amp_smooth = movmedian(amplitude, smoothWindow, 'Endpoints','shrink');
    amp_smooth = movmean(amp_smooth, smoothWindow, 'Endpoints','shrink');
    phase_smooth = movmedian(phase_deg, smoothWindow, 'Endpoints','shrink');
    phase_smooth = movmean(phase_smooth, smoothWindow, 'Endpoints','shrink');
else
    amp_smooth = amplitude;
    phase_smooth = phase_deg;
end

%% Compute derivatives (dV/df)
% Avoid edge artifacts by ignoring first/last points when searching
dAmp_df = gradient(amp_smooth, freqMHz);      % V per MHz
dPhase_df = gradient(phase_smooth, freqMHz);  % deg per MHz

%% Sanity check: remove Inf/NaN
dAmp_df(~isfinite(dAmp_df)) = 0;
dPhase_df(~isfinite(dPhase_df)) = 0;

%% Determine working point frequency
switch method
    case 'auto_amp_max_slope'
        % exclude first and last few points to avoid edge artifacts
        searchIdx = 2:length(freqMHz)-1;
        if choose_positive_slope
            posIdx = searchIdx(dAmp_df(searchIdx) > 0);
            if isempty(posIdx)
                error('No positive slope found in the search range.');
            end
            [~, k] = max(abs(dAmp_df(posIdx)));
            idx = posIdx(k);
        else
            [~, idx_rel] = max(abs(dAmp_df(searchIdx)));
            idx = searchIdx(idx_rel);
        end
        
    case 'auto_phase_max_slope'
        searchIdx = 2:length(freqMHz)-1;
        if choose_positive_slope
            posIdx = searchIdx(dPhase_df(searchIdx) > 0);
            if isempty(posIdx)
                error('No positive phase slope found in the search range.');
            end
            [~, k] = max(abs(dPhase_df(posIdx)));
            idx = posIdx(k);
        else
            [~, idx_rel] = max(abs(dPhase_df(searchIdx)));
            idx = searchIdx(idx_rel);
        end
        
    case 'user'
        if isempty(user_freq)
            error('user_freq must be set when method==''user''.');
        end
        [~, idx] = min(abs(freqMHz - user_freq));
    otherwise
        error('Unknown method: %s', method);
end

%% Working point info
wp_freq = freqMHz(idx);             % working point frequency (MHz)
wp_amp  = amp_smooth(idx);          % amplitude at WP (V)
wp_dVdf = dAmp_df(idx);             % slope V/MHz at WP
wp_dPhase_df = dPhase_df(idx);      % deg/MHz at WP

fprintf('Working point (method=%s):\n', method);
fprintf('  Frequency = %.6f MHz\n', wp_freq);
fprintf('  Amplitude = %.6g V\n', wp_amp);
fprintf('  dV/df     = %.6g V/MHz\n', wp_dVdf);
fprintf('  dPhase/df = %.6g deg/MHz\n\n', wp_dPhase_df);

%% Plot: Demod X & Y with working point
figure('Name','Demod X & Y','NumberTitle','off','Color','w');
plot(freqMHz, demodX, '-', 'LineWidth', 1.2); hold on;
plot(freqMHz, demodY, '-', 'LineWidth', 1.2);
yl = ylim;
plot([wp_freq wp_freq], yl, '--k', 'LineWidth', 1.2);
plot(wp_freq, demodX(idx), 'ob', 'MarkerFaceColor','b');
plot(wp_freq, demodY(idx), 'or', 'MarkerFaceColor','r');
xlabel('Frequency (MHz)'); ylabel('Voltage (V)');
title('ODMR demod X & Y');
legend('Demod X','Demod Y','Working point','Location','best');
text(wp_freq, yl(1) + 0.05*(yl(2)-yl(1)), sprintf('WP = %.4f MHz', wp_freq),...
    'HorizontalAlignment','center','BackgroundColor','w');
grid on; xlim([min(freqMHz) max(freqMHz)]);

%% Plot: Amplitude (raw & smooth) and mark slope
figure('Name','Amplitude & slope','NumberTitle','off','Color','w');
plot(freqMHz, amplitude, '-', 'LineWidth', 1); hold on;
plot(freqMHz, amp_smooth, '--', 'LineWidth', 1.5);
plot([wp_freq wp_freq], ylim, '--k', 'LineWidth', 1.2);
plot(wp_freq, amp_smooth(idx), 'sk', 'MarkerFaceColor','k');
xlabel('Frequency (MHz)'); ylabel('Amplitude (V)');
legend('Raw amp','Smoothed amp','Working point','Location','best');
title('ODMR Amplitude with Working Point');
grid on; xlim([min(freqMHz) max(freqMHz)]);

% Local linear slope line
slope_line_x = wp_freq + ([-1 1]) * 0.05*(max(freqMHz)-min(freqMHz))/100;
slope_line_y = amp_smooth(idx) + wp_dVdf * (slope_line_x - wp_freq);
plot(slope_line_x, slope_line_y, '-k', 'LineWidth', 1.5);
yl = ylim;
text(wp_freq, yl(2) - 0.08*(yl(2)-yl(1)), ...
    sprintf('dV/df = %.3g V/MHz', wp_dVdf), ...
    'HorizontalAlignment','center','BackgroundColor','w');

%% Plot: Phase and its derivative, mark WP
figure('Name','Phase & slope','NumberTitle','off','Color','w');
subplot(2,1,1);
plot(freqMHz, phase_deg, '-', 'LineWidth', 1); hold on;
plot(freqMHz, phase_smooth, '--', 'LineWidth', 1.2);
plot([wp_freq wp_freq], ylim, '--k', 'LineWidth', 1.2);
plot(wp_freq, phase_smooth(idx), 'sk', 'MarkerFaceColor','k');
xlabel('Frequency (MHz)'); ylabel('Phase (deg)');
title('ODMR Phase');
legend('Raw phase','Smoothed phase','Working point','Location','best');
grid on; xlim([min(freqMHz) max(freqMHz)]);

subplot(2,1,2);
plot(freqMHz, dPhase_df, '-', 'LineWidth', 1); hold on;
plot([wp_freq wp_freq], ylim, '--k', 'LineWidth', 1.2);
plot(wp_freq, dPhase_df(idx), 'sk', 'MarkerFaceColor','k');
xlabel('Frequency (MHz)'); ylabel('dPhase/df (deg/MHz)');
title('Phase slope (dPhase/df)');
grid on; xlim([min(freqMHz) max(freqMHz)]);
text(wp_freq, dPhase_df(idx), sprintf('  %.3g deg/MHz', dPhase_df(idx)), 'BackgroundColor','w');

%% Save results struct (optional)
results.wp_freq = wp_freq;
results.wp_amp = wp_amp;
results.wp_dVdf = wp_dVdf;
results.wp_dPhase_df = wp_dPhase_df;
% save('odmr_wp_results.mat','results');

% End of script
