%% Bridge Vibration Signal: Decomposition & Reconstruction Pipeline
clear; clc; close all;

% --- 1. Load and Extract One Representative Bridge Channel ---
mat_file = '2012-01-31 11-VIB.mat'; % Set to '' to use a synthetic test signal
ch_idx   = 14;  % Channel number to extract
win_sec  = 20;  % Analysis window in seconds (set to inf to use the entire signal)
fs       = 20;  % Sampling frequency [Hz] (overwritten if fs exists in the MAT file)

x = [];
if ~isempty(mat_file)
    info_list = whos('-file', mat_file);
    fprintf('Variables in %s:\n', mat_file);
    disp({info_list.name; info_list.size; info_list.class});

    S = load(mat_file);
    if isfield(S, 'fs') && isscalar(S.fs)
        fs = double(S.fs);
    end

    candidates = {'x', 'data', 'vib', 'accel', 'signal'};
    var_name = '';
    for k = 1:numel(candidates)
        if isfield(S, candidates{k}) && isnumeric(S.(candidates{k}))
            var_name = candidates{k};
            break;
        end
    end
    if isempty(var_name)
        for k = 1:numel(info_list)
            v = S.(info_list(k).name);
            if isnumeric(v) && ndims(v) == 2 && numel(v) > 10
                var_name = info_list(k).name;
                break;
            end
        end
    end
    if isempty(var_name)
        error('No valid numeric matrix found. Please inspect the MAT file using whos(''-file'', mat_file).');
    end

    raw_mat = double(S.(var_name));
    fprintf('Using variable "%s" with size [%s]\n', var_name, num2str(size(raw_mat)));

    if isvector(raw_mat)
        x = raw_mat(:);
    elseif size(raw_mat, 2) <= 64 && size(raw_mat, 1) > size(raw_mat, 2)
        ch_idx = min(max(1, ch_idx), size(raw_mat, 2));
        x = raw_mat(:, ch_idx);
    else
        ch_idx = min(max(1, ch_idx), size(raw_mat, 1));
        x = raw_mat(ch_idx, :)';
    end

    if isfinite(win_sec)
        n_keep = min(numel(x), round(win_sec * fs));
        x = x(1:n_keep);
    end
else
    t_tmp = (0:1/fs:20-1/fs)';
    x = 0.512 + 0.002*(t_tmp/20) + 0.8*sin(2*pi*2.7*t_tmp) + 0.25*sin(2*pi*6.4*t_tmp) + 0.08*randn(size(t_tmp));
end

x = x(:);
N = numel(x);
t = (0:N-1)' / fs;

% --- 1b. Remove Linear Trend and Retain Both Raw and Detrended Signals ---
x_detrend = detrend(x);
x_input   = x_detrend; % Use the detrended signal as the common input for all methods

figure('Name', 'Raw vs Detrended', 'Color', 'w', 'Position', [60 60 1000 500]);
subplot(2,1,1);
plot(t, x, 'k', 'LineWidth', 0.9); grid on;
xlabel('Time (s)'); ylabel('Acceleration');
title(sprintf('Original Signal (ch=%d, fs=%.1f Hz)', ch_idx, fs));

subplot(2,1,2);
plot(t, x_detrend, 'b', 'LineWidth', 0.9); grid on;
xlabel('Time (s)'); ylabel('Acceleration');
title('Detrended Signal (Linear Trend Removed)');

% --- 2. Analyze the Detrended Signal Using STFT ---
win_len  = max(8, min(N, round(1.0 * fs)));
win      = hann(win_len, 'periodic');
noverlap = min(win_len - 1, round(0.9 * win_len));
nfft     = max(2^nextpow2(win_len * 4), 2048);

[S_stft, f_stft, tau_stft] = stft(x_input, fs, ...
    'Window', win, 'OverlapLength', noverlap, 'FFTLength', nfft, 'FrequencyRange', 'onesided');
S_db = 10*log10(abs(S_stft).^2 + eps);

% --- 3. Butterworth Zero-Phase Low-Pass Filtering ---
fc_low = min(8, 0.8 * (fs/2));
Wn = min(fc_low / (fs/2), 0.95);
[b_bw, a_bw] = butter(6, Wn, 'low');
x_bw = filtfilt(b_bw, a_bw, x_input);

% Figure 1: Detrended Signal, STFT, and Butterworth Filtering
figure('Name', 'Milestone 1: Detrended, STFT, Butterworth', 'Color', 'w', 'Position', [80 80 1200 720]);
subplot(3,1,1);
plot(t, x_input, 'k', 'LineWidth', 0.9); grid on;
xlabel('Time (s)'); ylabel('Acceleration');
title(sprintf('Detrended Bridge Signal (ch=%d, fs=%.1f Hz)', ch_idx, fs));

subplot(3,1,2);
imagesc(tau_stft, f_stft, S_db); axis xy; ylim([0, fs/2]);
cb = colorbar;
cb.Color = 'k';
xlabel('Time (s)'); ylabel('Frequency (Hz)');
title('STFT Spectrogram of Detrended Signal (dB)');

subplot(3,1,3);
plot(t, x_input, 'Color', [0.65 0.65 0.65]); hold on;
plot(t, x_bw, 'b', 'LineWidth', 1.2); grid on;
xlabel('Time (s)'); ylabel('Acceleration');
title(sprintf('Butterworth Low-Pass Filtering (fc = %.1f Hz)', fc_low));
legend('Detrended Input', 'Butterworth', 'Location', 'best');

% --- 4. EMD Decomposition and Reconstruction ---
has_emd = (exist('emd', 'file') == 2);
if has_emd
    [imf, res] = emd(x_input, 'Interpolation', 'pchip');
    modes = [imf, res];
    if size(modes, 2) >= 2
        x_emd = sum(modes(:, 2:end), 2);
    else
        x_emd = modes;
    end
else
    warning('EMD function not found in the MATLAB path. Skipping EMD reconstruction.');
    x_emd = nan(size(x_input));
end

% --- 5. SSA Decomposition and Reconstruction with Singular Value Energy Analysis ---
L_ssa = min(round(2*fs), max(2, floor(N/3)));
comp_idx = 1:min(6, L_ssa);
if exist('ssa_filter', 'file') == 2
    x_ssa = ssa_filter(x_input, L_ssa, comp_idx);

    % Calculate singular value energy ratios for diagnostic purposes only.
    K_ssa = N - L_ssa + 1;
    X_ssa = zeros(L_ssa, K_ssa);
    for j = 1:K_ssa
        X_ssa(:, j) = x_input(j:j+L_ssa-1);
    end
    sv = svd(X_ssa, 'econ');
    sv_ratio = (sv.^2) / sum(sv.^2);
    cum_ratio = cumsum(sv_ratio);

    figure('Name', 'SSA Singular Value Energy', 'Color', 'w', 'Position', [100 100 900 380]);
    n_show = min(20, numel(sv_ratio));
    subplot(1,2,1);
    bar(1:n_show, sv_ratio(1:n_show)*100); grid on;
    xlabel('Component Index'); ylabel('Energy Share (%)');
    title('SSA Singular Value Energy');

    subplot(1,2,2);
    plot(1:n_show, cum_ratio(1:n_show)*100, '-o', 'LineWidth', 1.2); grid on;
    xlabel('Component Index'); ylabel('Cumulative Energy (%)');
    title('Cumulative Energy (Selected Components 1–6)');
else
    warning('ssa_filter.m not found in the MATLAB path. Skipping SSA reconstruction.');
    x_ssa = nan(size(x_input));
end

% --- 6. Calculate Residuals and Compare Reconstructed Signals ---
r_bw  = x_input - x_bw;
r_emd = x_input - x_emd;
r_ssa = x_input - x_ssa;

figure('Name', 'Residual Comparison', 'Color', 'w', 'Position', [110 110 1000 680]);
subplot(3,1,1);
plot(t, r_bw, 'b'); grid on;
title('Butterworth Residual (x\_input - x\_bw)');
xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,1,2);
plot(t, r_emd, 'r'); grid on;
title('EMD Residual (x\_input - x\_emd)');
xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,1,3);
plot(t, r_ssa, 'g'); grid on;
title('SSA Residual (x\_input - x\_ssa)');
xlabel('Time (s)'); ylabel('Amplitude');

figure('Name', 'Reconstructed Signal Comparison', 'Color', 'w', 'Position', [130 130 1100 620]);
subplot(2,1,1);
plot(t, x_input, 'k', 'LineWidth', 1.2); hold on;
plot(t, x_bw, 'b--', 'LineWidth', 1.0);
plot(t, x_emd, 'r-.', 'LineWidth', 1.0);
plot(t, x_ssa, 'g:', 'LineWidth', 1.3);
grid on;
xlabel('Time (s)'); ylabel('Acceleration');
title('Signal Reconstruction Comparison (Full Window)');
lgd1 = legend('Detrended Input', 'Butterworth', 'EMD', 'SSA', 'Location', 'southwest');
lgd1.Units = 'pixels';
pos = lgd1.Position;
pos(1) = pos(1) + 150;
lgd1.Position = pos;

subplot(2,1,2);
idx_zoom = (t >= 5) & (t <= 10);
plot(t(idx_zoom), x_input(idx_zoom), 'k', 'LineWidth', 1.3); hold on;
plot(t(idx_zoom), x_bw(idx_zoom), 'b--', 'LineWidth', 1.1);
plot(t(idx_zoom), x_emd(idx_zoom), 'r-.', 'LineWidth', 1.1);
plot(t(idx_zoom), x_ssa(idx_zoom), 'g:', 'LineWidth', 1.4);
grid on;
xlabel('Time (s)'); ylabel('Acceleration');
title('Zoomed View (5–10 s)');
lgd2 = legend('Detrended Input', 'Butterworth', 'EMD', 'SSA', 'Location', 'southwest');
lgd2.Units = 'pixels';
pos = lgd2.Position;
pos(1) = pos(1) + 15;
lgd2.Position = pos;

% --- 7. Quantitative Comparison and PSD Analysis ---
psd_win  = hann(win_len, 'periodic');
nfft_psd = max(2^nextpow2(win_len), nfft);
[pxx_raw, f_psd] = pwelch(x_input, psd_win, noverlap, nfft_psd, fs);
pxx_bw = pwelch(x_bw, psd_win, noverlap, nfft_psd, fs);

rmse_bw = sqrt(mean(r_bw.^2));
fprintf('RMSE vs Detrended Input | Butterworth: %.6f', rmse_bw);

has_emd_valid = all(isfinite(x_emd));
if has_emd_valid
    pxx_emd  = pwelch(x_emd, psd_win, noverlap, nfft_psd, fs);
    rmse_emd = sqrt(mean(r_emd.^2));
    fprintf(' | EMD: %.6f', rmse_emd);
end

has_ssa_valid = all(isfinite(x_ssa));
if has_ssa_valid
    pxx_ssa  = pwelch(x_ssa, psd_win, noverlap, nfft_psd, fs);
    rmse_ssa = sqrt(mean(r_ssa.^2));
    fprintf(' | SSA: %.6f', rmse_ssa);
end
fprintf('\n');

figure('Name', 'Spectral Retention (PSD)', 'Color', 'w', 'Position', [150 150 950 460]);
semilogy(f_psd, pxx_raw, 'k', 'LineWidth', 1.2); hold on;
semilogy(f_psd, pxx_bw, 'b--', 'LineWidth', 1.1);
leg_entries = {'Detrended Input', 'Butterworth'};

if has_emd_valid
    semilogy(f_psd, pxx_emd, 'r-.', 'LineWidth', 1.1);
    leg_entries{end+1} = 'EMD';
end
if has_ssa_valid
    semilogy(f_psd, pxx_ssa, 'g:', 'LineWidth', 1.4);
    leg_entries{end+1} = 'SSA';
end
xlim([0, fs/2]); grid on;
xlabel('Frequency (Hz)'); ylabel('PSD');
title('PSD Comparison Across Methods (Detrended Input)');
legend(leg_entries, 'Location', 'southwest');

% --- 8. Apply Consistent Plot Formatting to All Figures ---
fig_list = findall(groot, 'Type', 'figure');

for i = 1:numel(fig_list)

    % Format axes
    ax_list = findall(fig_list(i), 'Type', 'axes');

    for j = 1:numel(ax_list)
        set(ax_list(j), ...
            'Color', 'w', ...
            'XColor', 'k', ...
            'YColor', 'k', ...
            'FontName', 'Arial', ...
            'FontSize', 11, ...
            'FontWeight', 'bold', ...
            'LineWidth', 1.2, ...
            'GridColor', [0.25 0.25 0.25], ...
            'GridAlpha', 0.25);
    end

    % Format axis labels and titles
    text_list = findall(fig_list(i), 'Type', 'text');

    set(text_list, ...
        'Color', 'k', ...
        'FontName', 'Arial', ...
        'FontWeight', 'bold');

    % Format legends
    legend_list = findall(fig_list(i), 'Type', 'legend');

    for j = 1:numel(legend_list)
        set(legend_list(j), ...
            'TextColor', 'k', ...
            'Color', 'w', ...
            'EdgeColor', 'k', ...
            'LineWidth', 1, ...
            'FontSize', 10);
    end

end