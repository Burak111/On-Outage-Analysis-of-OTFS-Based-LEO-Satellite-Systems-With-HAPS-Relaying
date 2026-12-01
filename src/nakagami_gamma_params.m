function [shape, rate] = nakagami_gamma_params(NM, m)
%NAKAGAMI_GAMMA_PARAMS Gamma approximation of phi_rd (shape and rate).
shape = NM * (m - 2);
rate  = NM * (m - 1) * (m - 2) / m;
end
