%% fig3c_outage_end_to_end.m
% Reproduces Fig. 3(c) of the paper: end-to-end outage probability of the
% decode-and-forward LEO satellite - HAPS - BS system,
%     P_out = P_sr + P_rd - P_sr * P_rd,
% with a shadowed-Rician first link (frequent heavy shadowing, K antennas)
% and a Nakagami-m (m = 8) second link, for K = 8, 16 and N = M = 8, 16.
% Lines: analytical (Gaussian and Gamma approximations). Markers: simulation.
%
% Runtime note: n_mc = 1e7 Monte Carlo samples per curve (as in the paper)
% takes a long time. Reduce n_mc for a quick check.

close all; clc;
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'src'));
rng(1);

n_mc = 1e7;
m_rd = 8;                           % Nakagami-m parameter of the HAPS-BS link
fhs  = channel_params('FHS');
cases = [ 8,  8;                    % [K, N = M]
          8, 16;
         16,  8;
         16, 16];
snr_max = [2, 1.5, 4, 2.5];         % upper end of each SNR sweep (dB)
styles  = {'--', '-', ':', '-.'};
colors  = [0.4660 0.6740 0.1880; 0.9290 0.4940 0.1250; 0.8500 0.1250 0.0980; 0 0.4470 0.7410];

fig = figure('Color', 'w'); ax = gca; hold(ax, 'on');
set(ax, 'YScale', 'log'); grid(ax, 'on');
for i = 1:size(cases, 1)
    K = cases(i, 1);  N = cases(i, 2);  M = N;
    snr_dB = linspace(0, snr_max(i), 20);
    snr = 10.^(snr_dB / 10);

    P1_th  = outage_sr(snr, K, N, M, fhs);
    P2_th  = outage_nakagami(snr, N, M, m_rd);
    P1_sim = sim_outage(snr, sample_phi_sr(n_mc, K, N*M, fhs));
    P2_sim = sim_outage(snr, sample_phi_nakagami(n_mc, N*M, m_rd));

    P_th  = P1_th  + P2_th  - P1_th  .* P2_th;
    P_sim = P1_sim + P2_sim - P1_sim .* P2_sim;
    plot(ax, snr_dB, P_th, styles{i}, 'Color', colors(i,:), 'LineWidth', 2.5, ...
         'DisplayName', sprintf('$K = %d, N = M = %d$', K, N));
    plot(ax, snr_dB, P_sim, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 5, 'HandleVisibility', 'off');
    fprintf('K = %2d, N = M = %2d done\n', K, N);
end
plot(ax, nan, nan, 'kd', 'MarkerFaceColor', 'k', 'DisplayName', 'Simulation');
legend(ax, 'Interpreter', 'latex', 'Location', 'southwest');
xlim(ax, [0 1.6]); ylim(ax, [1e-5 1]);
xlabel(ax, 'Average SNR (dB)'); ylabel(ax, 'Outage probability');

out = fullfile(root, 'results');
if ~isfolder(out), mkdir(out); end
exportgraphics(fig, fullfile(out, 'fig3c_outage_end_to_end.png'), 'Resolution', 200);
