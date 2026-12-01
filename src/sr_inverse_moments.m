function [E1, E2] = sr_inverse_moments(K, ch)
%SR_INVERSE_MOMENTS Closed-form E[1/rho] and E[1/rho^2] of the MRT gain.
%   [E1, E2] = sr_inverse_moments(K, ch) returns the first two inverse
%   moments of rho = sum_{k=1}^{K} |h_k|^2, where h_k are i.i.d.
%   shadowed-Rician channel coefficients with parameters ch.m (integer),
%   ch.b and ch.omega (see channel_params). K is the number of LEO-satellite
%   transmit antennas (K >= 3).
%
%   The mean and variance of the noise-enhancement factor phi_sr of the
%   first link follow as
%       E[phi_sr] = E1,   Var[phi_sr] = (E2 - E1^2) / (N*M).
%
%   The K-fold sum over (k_1, ..., k_K) of the closed-form expression is
%   evaluated by dynamic programming over the partial index sum, which is
%   equivalent to K nested loops but costs O(K^2 m^2) operations.

m = ch.m;  b = ch.b;  omega = ch.omega;
assert(K >= 3, 'sr_inverse_moments:K', 'E[1/rho^2] requires K >= 3.');
assert(m == round(m) && m >= 1, 'sr_inverse_moments:m', 'm must be a positive integer.');

alpha = (2*b*m / (2*b*m + omega))^m / (2*b);
beta_ = 1 / (2*b);
c     = omega / (2*b * (2*b*m + omega));

k  = 0:m-1;
xi = (-1).^k .* arrayfun(@(kk) prod((1-m) + (0:kk-1)), k) .* c.^k ./ factorial(k).^2;

% w(s+1): accumulated weight of all index tuples whose partial sum is s
w = xi;
for j = 2:K
    w_next = zeros(1, numel(w) + m - 1);
    for s = 0:numel(w)-1
        for kk = k
            w_next(s+kk+1) = w_next(s+kk+1) + w(s+1) * xi(kk+1) * beta(s+j-1, kk+1);
        end
    end
    w = w_next;
end

s  = 0:numel(w)-1;
E1 = alpha^K * sum(w .* gamma(s+K-1) ./ (beta_-c).^(s+K-1));
E2 = alpha^K * sum(w .* gamma(s+K-2) ./ (beta_-c).^(s+K-2));
end
