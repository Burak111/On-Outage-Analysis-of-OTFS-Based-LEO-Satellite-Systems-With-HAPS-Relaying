function P = outage_nakagami(snr, N, M, m)
%OUTAGE_NAKAGAMI Outage probability of the Nakagami-m second link (Gamma approximation).
%   P = outage_nakagami(snr, N, M, m) with snr the normalized average SNR
%   (linear, gamma_th = 0 dB). |h|^{-2} is inverse-gamma distributed and
%   phi_rd is moment-matched to a Gamma(shape, rate) distribution with
%       shape = N*M*(m-2),   rate = N*M*(m-1)*(m-2)/m   (m > 2),
%   so P_out = Pr(phi_rd > snr) = 1 - gammainc(rate*snr, shape).

assert(m > 2, 'outage_nakagami:m', 'The Gamma approximation requires m > 2.');
[shape, rate] = nakagami_gamma_params(N*M, m);
P = gammainc(rate * snr, shape, 'upper');
end
