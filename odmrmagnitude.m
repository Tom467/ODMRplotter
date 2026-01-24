%% plot_fm_odmr_magnitude_with_working_point.m
% FM ODMR spectrum using lock-in magnitude |R| = sqrt(X^2 + Y^2)
% with working point marked (maximum slope).
%
% CSV format:
%   col1: microwave frequency (MHz)
%   col2: demod X (V)
%   col3: demod Y (V)

clear; close all; clc;

%% User settings
filename = 'odmr_data.csv';   % <-- update filename
doSmooth = true;              % smooth magnitude before derivative
smoothWindow = 11;            % odd integer recommended

%% Read data
try
    raw = readmatrix(filename);
catch
    T = readtable(filename,'PreserveVariableNames',true);
    raw = table2array(T);
end

% Remove rows with NaN frequency
raw = raw(~isnan(raw(:,1)),:);

if size(raw,2) < 3
    error('CSV must contain at least 3 columns: freq (MHz), demod X (V), demod Y (V).');
end

freqMHz = raw(:,1);
demodX  = raw(:,2);
demodY  = raw(:,3);

% Sort by frequency
[freqMHz, idx] = sort(freqMHz);
demodX = demodX(idx);
demodY = demodY(idx);

% Remove duplicate frequencies
[freqMHz, ia] = unique(freqMHz);
demodX = demodX(ia);
demodY = demodY(ia);

%% Lock-in magnitude
R = sqrt(demodX.^2 + demodY.^2);   % |R|

%% Optional smoothing
if doSmooth
    if mod(smoothWindow,2)==0
        smoothWindow = smoothWindow + 1;
    end
    R_smooth = movmedian(R, smoothWindow, 'Endpoints','shrink');
    R_smooth = movmean(R_smooth, smoothWindow, 'Endpoints','shrink');
else
    R_smooth = R;
end

%% Derivative d|R|/df
dR_df = gradient(R_smooth, freqMHz);  % V/MHz
dR_df(~isfinite(dR_df)) = 0;

%% Working point: maximum slope magnitude
searchIdx = 2:length(freqMHz)-1;  % avoid edges
[~, k] = max(abs(dR_df(searchIdx)));
wp_idx = searchIdx(k);

wp_freq  = freqMHz(wp_idx);
wp_R     = R_smooth(wp_idx);
wp_slope = dR_df(wp_idx);

fprintf('Working point:\n');
fprintf('  Frequency = %.6f MHz\n', wp_freq);
fprintf('  |R|       = %.6g V\n', wp_R);
fprintf('  d|R|/df   = %.6g V/MHz\n', wp_slope);

%% Plot: FM ODMR magnitude only
figure('Color','w','Name','FM ODMR Magnitude');

plot(freqMHz, R_smooth, 'b-', 'LineWidth', 1.8); hold on;

% Working point indicators
%yl = ylim;
% Working point indicators
xline(wp_freq, '--k', 'LineWidth', 1.2);
plot(wp_freq, wp_R, 'sk', 'MarkerFaceColor','k');


xlabel('Microwave frequency (MHz)');
ylabel('Lock-in magnitude |R| (V)');
%title('FM ODMR spectrum (lock-in magnitude)');
grid on;
xlim([min(freqMHz) max(freqMHz)]);

% Move annotation to top-right corner (away from peaks)
text(0.5, 0.95, ...
    sprintf('Working point = %.4f MHz', wp_freq), ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','top', ...
    'BackgroundColor','w', ...
    'EdgeColor','none');

%% End of script
