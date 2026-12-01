function P = outage_sr(snr, K, N, M, ch)
%OUTAGE_SR Outage probability of the shadowed-Rician first link (Gaussian approximation).
%   P = outage_sr(snr, K, N, M, ch) with snr the normalized average SNR
%   (linear, gamma_th = 0 dB). phi_sr is approximated as Gaussian with the
%   closed-form mean and variance of sr_inverse_moments, so
%       P_out = Q( (snr - E[phi_sr]) / sqrt(Var[phi_sr]) ).

[E1, E2] = sr_inverse_moments(K, ch);
mu = E1;
sigma = sqrt((E2 - E1^2) / (N*M));
P = 0.5 * erfc(((snr - mu) / sigma) / sqrt(2));
end
