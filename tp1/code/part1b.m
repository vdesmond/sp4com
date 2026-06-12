% part i(b): matched filter output

clear; close all; clc;

m     = 4;
M     = 10000;
theta = 2*pi * 20/360;
phi   = 2*pi * 25/360;
SNR   = 30;
SIR_vec    = [-5, 10, 100];
SIR_labels = {'-5 dB', '10 dB', '100 dB'};

figure('Position', [100 100 1200 400]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for idx = 1:3
    SIR = SIR_vec(idx);

    [y, a, h] = signalgen(m, M, theta, phi, SIR, SNR);

    % unbiased mf: a_hat = (1/||h||^2) h^H y
    h_norm2 = h' * h;
    a_hat   = (h' * y) / h_norm2;

    % output snr
    a_tilde    = a - a_hat;
    sigma2     = mean(abs(a_tilde).^2);
    SNR_out_dB = 10*log10(1 / sigma2);

    % constellation
    ax = nexttile(tl, idx);
    axtoolbar(ax, 'Visible', 'off');
    scatter(real(a_hat), imag(a_hat), 1, [0.2 0.5 0.8], 'filled', 'MarkerFaceAlpha', 0.3);
    hold on;
    ideal = [1+1j, 1-1j, -1+1j, -1-1j] / sqrt(2);
    scatter(real(ideal), imag(ideal), 80, 'r', 'x', 'LineWidth', 2);
    hold off;

    axis equal;
    xlim([-2.5 2.5]); ylim([-2.5 2.5]);
    grid on;
    set(gca, 'FontSize', 10, 'TickLabelInterpreter', 'latex', 'Box', 'on');
    title(sprintf('SIR = %s\nSNR_{out} = %.1f dB', SIR_labels{idx}, SNR_out_dB));
    legend({'MF output', 'Ideal QPSK'}, 'Location', 'northeast', 'Interpreter', 'latex');

    fprintf('SIR = %5s  -->  SNR_out = %6.2f dB\n', SIR_labels{idx}, SNR_out_dB);
end

xlabel(tl, '$\mathrm{Re}(\hat{a}[k])$', 'Interpreter', 'latex');
ylabel(tl, '$\mathrm{Im}(\hat{a}[k])$', 'Interpreter', 'latex');
sgtitle('Unbiased MF output constellation  (M = 10000, SNR = 30 dB)', 'Interpreter', 'latex');

set(gcf, 'PaperPositionMode', 'auto');
exportgraphics(gcf, 'part1b_constellation.png', 'Resolution', 300, 'Padding', 'tight');
