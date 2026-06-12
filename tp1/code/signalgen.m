function [y, a, h] = signalgen(m, M, theta, phi, SIR, SNR)
%  generates the received signal matrix, symbol vector, and channel vector.
%
%   inputs
%   ------
%   m     : number of antennas
%   M     : number of time samples
%   theta : DOA of desired user w.r.t. ULA normal
%   phi   : DOA of interferer w.r.t. ULA normal
%   SIR   : Signal-to-Interference Ratio in dB
%   SNR   : Signal-to-Noise Ratio per antenna in dB
%
%   outputs
%   -------
%   y     : m x M  received signal matrix
%   a     : 1 x M  QPSK symbol vector
%   h     : m x 1  ULA steering vector for desired user

    % i'll first convert dB to linear
    SIR_lin = 10^(SIR / 10);
    SNR_lin = 10^(SNR / 10);

    % interferer and noise powers
    sigma_b2 = 1 / SIR_lin;
    sigma_u2 = 1 / SNR_lin;

    % here i'll compute the ULA steering vectors
    idx = (0 : m-1)';
    h   = exp(1j * pi * sin(theta) * idx);
    g   = exp(1j * pi/4) * exp(1j * pi * sin(phi) * idx);

    % i generate the qpsk symbols
    s_r = 2*randi([0 1], 1, M) - 1;
    s_i = 2*randi([0 1], 1, M) - 1;
    a   = (s_r + 1j * s_i) / sqrt(2);

    % i generate the interferer qpsk symbols
    t_r = 2*randi([0 1], 1, M) - 1;
    t_i = 2*randi([0 1], 1, M) - 1;
    b   = sqrt(sigma_b2) * (t_r + 1j * t_i) / sqrt(2);

    % spatiotemporally white noise
    u = sqrt(sigma_u2 / 2) * (randn(m, M) + 1j * randn(m, M));

    % received signal
    y = h * a + g * b + u;

end
