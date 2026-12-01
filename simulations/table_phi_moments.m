%% table_phi_moments.m
% Closed-form inverse moments E[1/rho] and E[1/rho^2] of the MRT gain
% rho = sum_k |h_k|^2 of the shadowed-Rician first link for K = 4, 8, 16 and
% both channels of Table I, checked against Monte Carlo. These values give
% the mean E[phi_sr] = E[1/rho] and the variance (E[1/rho^2] - E[1/rho]^2)/(N*M)
% of the Gaussian approximation used in Figs. 2 and 3.

clc;
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'src'));
rng(1);

n_mc = 1e6;
fprintf('%-16s %4s %10s %10s %11s %10s\n', 'Channel', 'K', 'E[1/rho]', '(MC)', 'E[1/rho^2]', '(MC)');
for name = {'FHS', 'Karasawa'}
    ch = channel_params(name{1});
    for K = [4, 8, 16]
        [E1, E2] = sr_inverse_moments(K, ch);
        x = sample_phi_sr(n_mc, K, 1, ch);          % N*M = 1  ->  phi = 1/rho
        fprintf('%-16s %4d %10.4f %10.4f %11.4f %10.4f\n', ch.name, K, E1, mean(x), E2, mean(x.^2));
    end
end
