% part ii(g): music-based channel estimation improvement

clear; close all; clc;

m        = 4;
M        = 11000;
theta    = 2*pi * 20/360;
phi      = 2*pi * 25/360;
SNR      = 30;
nu       = 0.1;
n_trans  = 1000;
SIR_vec    = [-5, 10, 100];
SIR_labels = {'SIR = -5 dB', 'SIR = 10 dB', 'SIR = 100 dB'};
colors     = [0.85 0.33 0.10; 0.47 0.67 0.19; 0.00 0.45 0.74];
ant_idx    = (0:m-1)';

fig = figure('Position', [100 150 1100 500]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for idx = 1:3
    SIR = SIR_vec(idx);

    [y, a, h_true] = signalgen(m, M, theta, phi, SIR, SNR);
    h_norm2 = real(h_true' * h_true);

    % lms + music loop
    h_est        = zeros(m, 1);
    err_lms      = zeros(1, M);
    err_music    = zeros(1, M);
    sum_sq_lms   = 0;
    sum_sq_music = 0;

    for k = 1:M
        % lms update
        w     = y(:, k) - h_est * a(k);
        h_est = h_est + nu * w * conj(a(k));

        % music projection onto ula manifold
        alpha_hat = angle(sum(conj(h_est(1:m-1)) .* h_est(2:m)));
        h_music   = exp(1j * alpha_hat * ant_idx);

        sq_lms   = real((h_true - h_est)'  * (h_true - h_est));
        sq_music = real((h_true - h_music)' * (h_true - h_music));

        err_lms(k)   = sq_lms   / h_norm2;
        err_music(k) = sq_music / h_norm2;

        if k > n_trans
            sum_sq_lms   = sum_sq_lms   + sq_lms;
            sum_sq_music = sum_sq_music + sq_music;
        end
    end

    rel_lms_dB   = 10*log10(sum_sq_lms   / ((M - n_trans) * h_norm2));
    rel_music_dB = 10*log10(sum_sq_music / ((M - n_trans) * h_norm2));

    fprintf('SIR = %6s  -->  LMS: %.2f dB  |  MUSIC: %.2f dB  (improvement: %.2f dB)\n', ...
            SIR_labels{idx}, rel_lms_dB, rel_music_dB, rel_lms_dB - rel_music_dB);

    ax = nexttile(tl, idx);
    axtoolbar(ax, 'Visible', 'off');
    hold on;

    lms_dB   = 10*log10(err_lms   + eps);
    music_dB = 10*log10(err_music + eps);

    plot(1:M, lms_dB,   'Color', [colors(idx,:) 0.15], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    plot(1:M, movmean(lms_dB,   50), '--', 'Color', colors(idx,:), ...
         'LineWidth', 1.6, 'DisplayName', sprintf('LMS (f): %.1f dB', rel_lms_dB));

    plot(1:M, music_dB, 'Color', [0 0 0 0.10], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    plot(1:M, movmean(music_dB, 50), '-',  'Color', [0 0 0], ...
         'LineWidth', 1.6, 'DisplayName', sprintf('MUSIC (g): %.1f dB', rel_music_dB));

    xline(n_trans, 'r--', 'LineWidth', 1.2, 'DisplayName', 'k = 1000');
    hold off;

    grid on; ylim([-70 5]);
    set(gca, 'FontSize', 10, 'TickLabelInterpreter', 'latex', 'Box', 'on');
    title(SIR_labels{idx}, 'Interpreter', 'latex');
    legend('Location', 'northeast', 'FontSize', 8, 'Interpreter', 'latex');
end

xlabel(tl, 'sample index k', 'Interpreter', 'latex');
ylabel(tl, '$10\log_{10}( \|h - \hat{h}[k]\|^2 / \|h\|^2 )\ (\mathrm{dB})$', 'Interpreter', 'latex');
sgtitle(sprintf('LMS vs MUSIC channel estimation  ($\\nu = %.1f$)', nu), 'Interpreter', 'latex');

figure(fig);
set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part2g_comparison.png', 'Resolution', 300, 'Padding', 'tight');
