% part i(e): dd signal-compensated nlms

clear; close all; clc;

m        = 4;
M        = 11000;
theta    = 2*pi * 20/360;
phi      = 2*pi * 25/360;
SNR      = 30;
mu_bar   = 0.01;
n_trans  = 1000;
SIR_vec    = [-5, 10, 100];
SIR_labels = {'SIR = -5 dB', 'SIR = 10 dB', 'SIR = 100 dB'};

fig_conv = figure('Position', [50 550 1200 350]);
tl_conv = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
fig_cons = figure('Position', [50 100 1200 400]);
tl_cons = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for idx = 1:3
    SIR = SIR_vec(idx);

    [y, a, h] = signalgen(m, M, theta, phi, SIR, SNR);

    h_norm2 = real(h' * h);

    % unbiased mf and blocking filter outputs
    d = (h' * y) / h_norm2;
    x = y - h * d;

    % two parallel icmfs
    f     = zeros(1, m);
    a_hat = zeros(1, M);
    ep    = zeros(1, M);

    for k = 1:M
        xk     = x(:, k);
        xnorm2 = real(xk' * xk);

        % icmf2: soft output and hard decision using f[k-1]
        a_hat(k) = d(k) - f * xk;
        a_hathat = sign(real(a_hat(k))) + 1j * sign(imag(a_hat(k)));

        % icmf1: dd-compensated update
        ep(k) = (d(k) - a_hathat) - f * xk;
        f     = f + (mu_bar / xnorm2) * ep(k) * xk';
    end

    % steady-state performance
    ss_idx     = (n_trans + 1) : M;
    a_tilde    = a(ss_idx) - a_hat(ss_idx);
    SNR_out_dB = 10*log10(1 / mean(abs(a_tilde).^2));

    fprintf('%6s  -->  SNR_out = %6.2f dB\n', SIR_labels{idx}, SNR_out_dB);

    % convergence plot
    figure(fig_conv);
    ax1 = nexttile(tl_conv, idx);
    axtoolbar(ax1, 'Visible', 'off');
    plot(1:M, 20*log10(abs(ep) + eps), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
    hold on;
    plot(1:M, movmean(20*log10(abs(ep) + eps), 50), 'b', 'LineWidth', 1.5);
    xline(n_trans, 'r--', 'LineWidth', 1.2, 'Label', 'k=1000');
    hold off;
    grid on;
    set(gca, 'FontSize', 10, 'TickLabelInterpreter', 'latex', 'Box', 'on');
    title(SIR_labels{idx}, 'Interpreter', 'latex');
    ylim([-40 10]);

    % constellation (steady-state only)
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
    title({SIR_labels{idx}, ['$SNR_{out} = ' num2str(SNR_out_dB, '%.1f') ' dB$']}, 'Interpreter', 'latex');
    legend({'DD-NLMS output', 'Ideal QPSK'}, 'Location', 'northeast', 'Interpreter', 'latex');
end

figure(fig_conv);
xlabel(tl_conv, 'sample index k', 'Interpreter', 'latex');
ylabel(tl_conv, '$20\\log_{10}|e^{\prime}[k]|\\ (\\mathrm{dB})$', 'Interpreter', 'latex');
sgtitle(sprintf('DD signal-compensated NLMS  ($\\bar{\\mu} = %.3f$)', mu_bar), 'Interpreter', 'latex');

figure(fig_cons);
xlabel(tl_cons, '$\mathrm{Re}(\hat{a}[k])$', 'Interpreter', 'latex');
ylabel(tl_cons, '$\mathrm{Im}(\hat{a}[k])$', 'Interpreter', 'latex');
sgtitle(sprintf('DD NLMS steady-state constellation  (last %d samples)', M - n_trans), 'Interpreter', 'latex');

figure(fig_conv);
set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part1e_convergence.png', 'Resolution', 300, 'Padding', 'tight');
figure(fig_cons);
set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part1e_constellation.png', 'Resolution', 300, 'Padding', 'tight');
