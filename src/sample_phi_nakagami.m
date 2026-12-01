function phi = sample_phi_nakagami(n, NM, m)
%SAMPLE_PHI_NAKAGAMI Monte Carlo samples of phi_rd for the Nakagami-m second link.
%   phi = sample_phi_nakagami(n, NM, m) draws n samples of
%       phi_rd = (1/NM) * sum_{l=1}^{NM} |h_l|^{-2},  |h_l| ~ Nakagami(m, 1),
%   for an integer m.

assert(m == round(m) && m >= 1, 'sample_phi_nakagami:m', 'm must be a positive integer.');
chunk = max(1, floor(4e6 / NM));
phi = zeros(n, 1);
for i0 = 1:chunk:n
    idx = i0:min(n, i0 + chunk - 1);
    g = zeros(numel(idx), NM);                 % |h|^2 ~ Gamma(m, 1/m)
    for i = 1:m
        g = g - log(rand(numel(idx), NM));
    end
    phi(idx) = mean(m ./ g, 2);
end
end
