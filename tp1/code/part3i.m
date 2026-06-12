% part iii(i): dd signal-compensated icmf with dd channel estimation

clear; close all; clc;

m        = 4;
M        = 11000;
theta    = 2*pi * 20/360;
phi      = 2*pi * 25/360;
SNR      = 30;
mu_bar   = 0.01;
nu       = 0.1;
n_train  = 500;
n_trans  = 1000;
SIR_vec    = [-5, 10, 100];
SIR_labels = {'SIR = -5 dB', 'SIR = 10 dB', 'SIR = 100 dB'};
colors     = [0.85 0.33 0.10; 0.47 0.67 0.19; 0.00 0.45 0.74];

fig_conv = figure('Position', [50  550 1200 350]);
tl_conv = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
fig_cons = figure('Position', [50  100 1200 400]);
tl_cons = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
fig_ch   = figure('Position', [100 200 900 500]);
axtoolbar(gca, 'Visible', 'off');
hold on;

for idx = 1:3
    SIR = SIR_vec(idx);

    [y, a, h_true] = signalgen(m, M, theta, phi, SIR, SNR);
    h_norm2 = real(h_true' * h_true);

    % initialise channel estimate, ic filter, and storage
    h_est    = zeros(m, 1);
    f        = zeros(1, m);
    a_hat    = zeros(1, M);
    ep       = zeros(1, M);
    err_ch   = zeros(1, M);
    sum_sq   = 0;

    for k = 1:M
        h_est_norm2 = real(h_est' * h_est);

        % avoid division by zero at k=1 when h_est is still zero
        if h_est_norm2 < 1e-12
            d_k = 0;
            x_k = y(:, k);
        else
            % unbiased mf output and blocking filter using estimated channel
            d_k = (h_est' * y(:, k)) / h_est_norm2;
            x_k = y(:, k) - h_est * d_k;
        end

        xnorm2 = real(x_k' * x_k);

        % icmf2: soft output and hard decision using f[k-1]
        a_hat(k) = d_k - f * x_k;
        a_hathat = sign(real(a_hat(k))) + 1j * sign(imag(a_hat(k)));

        % icmf1: dd signal-compensated update (as in part e)
        ep(k) = (d_k - a_hathat) - f * x_k;

        if xnorm2 > 1e-12
            f = f + (mu_bar / xnorm2) * ep(k) * x_k';
        end

        % channel estimation: training for k<=500, dd for k>500
        if k <= n_train
            % training: use true a[k]
            w     = y(:, k) - h_est * a(k);
            h_est = h_est + nu * w * conj(a(k));
        else
            % dd: use a_hat[k] from icmf output
            w     = y(:, k) - h_est * a_hat(k);
            h_est = h_est + nu * w * conj(a_hat(k));
        end

        % track channel estimation error
        sq_err    = real((h_true - h_est)' * (h_true - h_est));
        err_ch(k) = sq_err / h_norm2;

        if k > n_trans
            sum_sq = sum_sq + sq_err;
        end
    end

    % steady-state icmf performance (skip first n_trans samples)
    ss_idx     = (n_trans + 1) : M;
    a_tilde    = a(ss_idx) - a_hat(ss_idx);
    SNR_out_dB = 10*log10(1 / mean(abs(a_tilde).^2));

    % steady-state channel estimation error
    rel_ch_dB = 10*log10(sum_sq / ((M - n_trans) * h_norm2));

    fprintf('SIR = %6s  -->  SNR_out = %6.2f dB  |  ch. err = %.2f dB\n', ...
            SIR_labels{idx}, SNR_out_dB, rel_ch_dB);

    figure(fig_conv);
    ax1 = nexttile(tl_conv, idx);
    axtoolbar(ax1, 'Visible', 'off');
    plot(1:M, 20*log10(abs(ep) + eps), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
    hold on;
    plot(1:M, movmean(20*log10(abs(ep) + eps), 50), 'b', 'LineWidth', 1.5);
    xline(n_train, 'm--', 'LineWidth', 1.2, 'Label', 'k=500');
    xline(n_trans, 'r--', 'LineWidth', 1.2, 'Label', 'k=1000');
    hold off;
    grid on;
    set(gca, 'FontSize', 10, 'TickLabelInterpreter', 'latex', 'Box', 'on');
    title(SIR_labels{idx}, 'Interpreter', 'latex');
    ylim([-40 10]);

    figure(fig_cons);
    ax2 = nexttile(tl_cons, idx);
    axtoolbar(ax2, 'Visible', 'off');
    scatter(real(a_hat(ss_idx)), imag(a_hat(ss_idx)), 1, [0.2 0.5 0.8], ...
            'filled', 'MarkerFaceAlpha', 0.3);
    hold on;
    ideal = [1+1j, 1-1j, -1+1j, -1-1j] / sqrt(2);
    scatter(real(ideal), imag(ideal), 80, 'r', 'x', 'LineWidth', 2);
    hold off;
    axis equal; grid on;
    xlim([-2.5 2.5]); ylim([-2.5 2.5]);
    set(gca, 'FontSize', 10, 'TickLabelInterpreter', 'latex', 'Box', 'on');
    title({SIR_labels{idx}, sprintf('$SNR_{out} = %.1f~\\mathrm{dB}$', SNR_out_dB)}, 'Interpreter', 'latex');
    legend({'DD-ICMF output', 'Ideal QPSK'}, 'Location', 'northeast', 'Interpreter', 'latex');

    figure(fig_ch);
    ch_dB = 10*log10(err_ch + eps);
    plot(1:M, ch_dB, 'Color', [colors(idx,:) 0.15], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    plot(1:M, movmean(ch_dB, 50), 'Color', colors(idx,:), 'LineWidth', 1.8, ...
         'DisplayName', sprintf('%s  (%.1f dB)', SIR_labels{idx}, rel_ch_dB));
end

figure(fig_conv);
xlabel(tl_conv, 'sample index k', 'Interpreter', 'latex');
ylabel(tl_conv, '$20\log_{10}|e^{\prime}[k]|\ (\mathrm{dB})$', 'Interpreter', 'latex');
sgtitle(sprintf('DD-compensated ICMF + DD channel est.  ($\\bar{\\mu} = %.3f$, $\\nu = %.1f$)', mu_bar, nu), ...
        'Interpreter', 'latex');

figure(fig_cons);
xlabel(tl_cons, '$\mathrm{Re}(\hat{a}[k])$', 'Interpreter', 'latex');
ylabel(tl_cons, '$\mathrm{Im}(\hat{a}[k])$', 'Interpreter', 'latex');
sgtitle(sprintf('Steady-state constellation  (last %d samples)', M - n_trans), 'Interpreter', 'latex');

figure(fig_ch);
xline(n_train, 'm--', 'LineWidth', 1.2, 'DisplayName', 'k = 500 (end training)');
xline(n_trans, 'k--', 'LineWidth', 1.2, 'DisplayName', 'k = 1000');
hold off;
grid on;
set(gca, 'FontSize', 10, 'TickLabelInterpreter', 'latex', 'Box', 'on');
xlabel('sample index k', 'Interpreter', 'latex');
ylabel('$10\log_{10}( \|h - \hat{h}[k]\|^2 / \|h\|^2 )\ (\mathrm{dB})$', 'Interpreter', 'latex');
title(sprintf('Channel estimation error  ($\\nu = %.1f$)', nu), 'Interpreter', 'latex');
legend('Location', 'northeast', 'Interpreter', 'latex');
ylim([-60 15]);

figure(fig_conv);
set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part3i_convergence.png', 'Resolution', 300, 'Padding', 'tight');
figure(fig_cons);
set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part3i_constellation.png', 'Resolution', 300, 'Padding', 'tight');
figure(fig_ch);
set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part3i_channel_error.png', 'Resolution', 300, 'Padding', 'tight');
