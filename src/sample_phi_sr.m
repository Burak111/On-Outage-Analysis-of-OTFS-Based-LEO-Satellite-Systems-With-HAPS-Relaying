function phi = sample_phi_sr(n, K, NM, ch)
%SAMPLE_PHI_SR Monte Carlo samples of phi_sr for the shadowed-Rician first link.
%   phi = sample_phi_sr(n, K, NM, ch) draws n samples of
%       phi_sr = (1/NM) * sum_{l=1}^{NM} 1 / sum_{k=1}^{K} |h_{k,l}|^2,
%   with h_{k,l} = A exp(j*U) - Z, A ~ Rayleigh(sqrt(b)), U ~ U[0, 2*pi),
%   Z ~ Nakagami(m, omega). K is the number of transmit antennas and NM the
%   number of OTFS resource elements (N*M). The samples are generated in
%   chunks so that memory use stays bounded for large K and N*M.

chunk = max(1, floor(4e6 / (K * NM)));
phi = zeros(n, 1);
for i0 = 1:chunk:n
    idx = i0:min(n, i0 + chunk - 1);
    sz = [numel(idx), K, NM];
    A = sqrt(ch.b) * sqrt(-2 * log(rand(sz)));             % Rayleigh(sqrt(b))
    Z = sqrt(gamma_samples(sz, ch.m, ch.omega / ch.m));    % Nakagami(m, omega)
    h = A .* exp(1j * 2*pi * rand(sz)) - Z;
    phi(idx) = mean(1 ./ sum(abs(h).^2, 2), 3);
end
end

function g = gamma_samples(sz, m, scale)
% Gamma(m, scale) samples for integer m as a sum of m exponential variables
g = zeros(sz);
for i = 1:m
    g = g - log(rand(sz));
end
g = scale * g;
end
