%% fig3a_outage_vs_antennas.m
% Reproduces Fig. 3(a) of the paper: outage probability of the first
% (LEO satellite - HAPS) link versus the average SNR for K = 4, 8, 16
% transmit antennas, N = M = 8, under frequent heavy shadowing (FHS) and
% the Karasawa channel. Lines: Gaussian approximation. Markers: simulation.
%
% Runtime note: n_mc = 1e7 Monte Carlo samples per curve (as in the paper)
% takes a long time. Reduce n_mc for a quick check.

close all; clc;
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'src'));
rng(1);

n_mc = 1e7;
N = 8;  M = 8;
Ks = [4, 8, 16];
styles = {':', '-.', '--'};
colors = [0 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.4660 0.6740 0.1880];
% SNR range (dB) of each curve: rows = channel (FHS, Karasawa), columns = K
snr_ranges = {[2 6], [0 1.6], [-3 -2]; [1 5], [-1.5 0.5], [-4.5 -3]};
channels = {'FHS', 'Karasawa'};
markers = {'d', 's'};

fig = figure('Color', 'w'); ax = gca; hold(ax, 'on');
set(ax, 'YScale', 'log'); grid(ax, 'on');
for c = 1:2
    ch = channel_params(channels{c});
    for i = 1:numel(Ks)
        snr_dB = linspace(snr_ranges{c, i}(1), snr_ranges{c, i}(2), 20);
        snr = 10.^(snr_dB / 10);
        P_th  = outage_sr(snr, Ks(i), N, M, ch);
        P_sim = sim_outage(snr, sample_phi_sr(n_mc, Ks(i), N*M, ch));
        plot(ax, snr_dB, P_th, styles{i}, 'Color', colors(i,:), 'LineWidth', 2.5, 'HandleVisibility', 'off');
        plot(ax, snr_dB, P_sim, markers{c}, 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 5, 'HandleVisibility', 'off');
        fprintf('%-9s K = %2d done\n', channels{c}, Ks(i));
    end
end
plot(ax, nan, nan, 'kd', 'MarkerFaceColor', 'k', 'DisplayName', 'FHS (simulation)');
plot(ax, nan, nan, 'ks', 'MarkerFaceColor', 'k', 'DisplayName', 'Karasawa (simulation)');
for i = 1:numel(Ks)
    plot(ax, nan, nan, styles{i}, 'Color', colors(i,:), 'LineWidth', 2.5, 'DisplayName', sprintf('$K = %d$', Ks(i)));
end
legend(ax, 'Interpreter', 'latex', 'Location', 'southeast');
xlim(ax, [-6 6]); ylim(ax, [1e-5 1]);
xlabel(ax, 'Average SNR (dB)'); ylabel(ax, 'Outage probability');

out = fullfile(root, 'results');
if ~isfolder(out), mkdir(out); end
exportgraphics(fig, fullfile(out, 'fig3a_outage_vs_antennas.png'), 'Resolution', 200);
