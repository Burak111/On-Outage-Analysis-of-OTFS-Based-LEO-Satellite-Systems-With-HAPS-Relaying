%% animate_channel_hardening.m
% Creates docs/channel_hardening.gif: as the OTFS grid N x M grows, the
% noise-enhancement factor phi_sr of the LEO satellite - HAPS link
% concentrates around its mean, the Gaussian approximation becomes exact and
% the outage curve becomes steeper (K = 16 antennas, heavy shadowing).
% Left: histogram of phi_sr and the Gaussian approximation.
% Right: outage probability, analysis (lines) and simulation (markers).
%
% The GIF in docs/ was re-encoded with a single global palette to reduce
% its size (MATLAB writes a separate palette for every frame).

close all; clc;
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'src'));
rng(1);

K = 16;  ch = channel_params('FHS');
sizes = 2:16;                               % N = M
n_mc = 1e5;
[E1, E2] = sr_inverse_moments(K, ch);
snr_dB = linspace(-5.5, -1, 46);  snr = 10.^(snr_dB / 10);
x = linspace(0.25, 0.85, 600);
cmap = parula(numel(sizes) + 3);

fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 1100 430], 'Visible', 'off');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl); ax2 = nexttile(tl);
hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
set(ax2, 'YScale', 'log'); ylim(ax2, [1e-4 1]); xlim(ax2, snr_dB([1 end]));
xlabel(ax2, 'Average SNR (dB)'); ylabel(ax2, 'Outage probability');
title(ax2, 'First-link outage probability', 'FontWeight', 'normal');

out_dir = fullfile(root, 'docs');
if ~isfolder(out_dir), mkdir(out_dir); end
gif_file = fullfile(out_dir, 'channel_hardening.gif');
old = gobjects(0);
for f = 1:numel(sizes)
    N = sizes(f);  NM = N^2;
    phi = sample_phi_sr(n_mc, K, NM, ch);
    sd = sqrt((E2 - E1^2) / NM);

    % left: histogram vs Gaussian approximation
    cla(ax1); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    histogram(ax1, phi, 'BinLimits', x([1 end]), 'NumBins', 90, 'Normalization', 'pdf', ...
              'FaceColor', [0.65 0.75 0.9], 'EdgeColor', 'none');
    plot(ax1, x, exp(-0.5 * ((x - E1) / sd).^2) / (sd * sqrt(2*pi)), 'Color', [0.85 0.2 0.1], 'LineWidth', 2.5);
    xline(ax1, E1, 'k:', 'LineWidth', 1);
    xlim(ax1, x([1 end])); ylim(ax1, [0 50]);
    xlabel(ax1, '$\phi_{sr}$', 'Interpreter', 'latex'); ylabel(ax1, 'Probability density function');
    legend(ax1, {'Simulation', 'Gaussian approximation'}, 'Location', 'northeast');
    title(ax1, sprintf('Distribution of \\phi_{sr}  (N = M = %d)', N), 'FontWeight', 'normal');

    % right: fade previous curves, add the current one
    set(old, 'Color', [0.82 0.82 0.82], 'MarkerFaceColor', [0.82 0.82 0.82], 'MarkerEdgeColor', [0.82 0.82 0.82]);
    c = cmap(f, :);
    P_sim = sim_outage(snr, phi);  P_sim(P_sim == 0) = nan;
    old(end+1) = plot(ax2, snr_dB, outage_sr(snr, K, N, N, ch), '-', 'Color', c, 'LineWidth', 2.5); %#ok<SAGROW>
    old(end+1) = plot(ax2, snr_dB, P_sim, 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 4);  %#ok<SAGROW>
    text_handle = findobj(ax2, 'Tag', 'nm');  delete(text_handle);
    text(ax2, -5.3, 2e-4, sprintf('N = M = %d', N), 'FontSize', 13, 'FontWeight', 'bold', 'Color', c, 'Tag', 'nm');

    title(tl, sprintf('OTFS-based LEO satellite \\rightarrow HAPS link: K = %d antennas, heavy shadowing', K), ...
          'FontWeight', 'bold');
    drawnow;
    rgb = print(fig, '-RGBImage', '-r0');
    [A, map] = rgb2ind(rgb, 128, 'nodither');
    delay = 0.55 + 1.5 * (f == numel(sizes));
    if f == 1
        imwrite(A, map, gif_file, 'gif', 'LoopCount', Inf, 'DelayTime', delay);
    else
        imwrite(A, map, gif_file, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
    end
    fprintf('N = M = %d\n', N);
end
fprintf('Saved %s\n', gif_file);
