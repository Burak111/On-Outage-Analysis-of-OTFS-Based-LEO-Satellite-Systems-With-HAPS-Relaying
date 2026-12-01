%% fig2_phi_pdf_approximation.m
% Reproduces Fig. 2 of the paper: histograms of the noise-enhancement factor
% phi and the analytical approximations.
%   (a) first link (shadowed Rician, FHS), K = 4,  N = M = 4  -> Gaussian
%   (b) second link (Nakagami-m),          m = 3, N = M = 4  -> Gamma
%   (c) first link (shadowed Rician, FHS), K = 16, N = M = 8  -> Gaussian
%   (d) second link (Nakagami-m),          m = 8, N = M = 8  -> Gamma
% The normalized mean squared error (NMSE) and the Kullback-Leibler
% divergence between histogram and approximation are printed for each panel.

close all; clc;
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'src'));
rng(1);

n_mc = 1e5;                         % samples per histogram (as in the paper)
fhs  = channel_params('FHS');

panels = {
    % title, link, K or m, N (= M), xlim of the histogram, range of the pdf curve
    '(a) K = 4, N = M = 4',  'sr',        4, 4, [1 5.5],    [0 6]
    '(b) N = M = 4, m = 3',  'nakagami',  3, 4, [0.4 4],    [0 4]
    '(c) K = 16, N = M = 8', 'sr',       16, 8, [0.45 0.6], [0.4 0.65]
    '(d) N = M = 8, m = 8',  'nakagami',  8, 8, [0.9 1.4],  [0.9 1.5]
};

fig = figure('Color', 'w', 'Position', [100 100 1000 700]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
fprintf('%-24s %10s %10s\n', 'Panel', 'NMSE', 'KL div.');
for p = 1:size(panels, 1)
    [label, link, par, N, xl, pr] = panels{p, :};
    NM = N^2;
    if strcmp(link, 'sr')
        phi = sample_phi_sr(n_mc, par, NM, fhs);
        [E1, E2] = sr_inverse_moments(par, fhs);
        mu = E1;  sd = sqrt((E2 - E1^2) / NM);
        pdf = @(x) exp(-0.5 * ((x - mu) / sd).^2) / (sd * sqrt(2*pi));
        approx_name = 'Gaussian';
    else
        phi = sample_phi_nakagami(n_mc, NM, par);
        [shape, rate] = nakagami_gamma_params(NM, par);
        pdf = @(x) exp(shape*log(rate) - gammaln(shape) + (shape-1)*log(x) - rate*x);
        approx_name = 'Gamma';
    end

    ax = nexttile(tl);
    h = histogram(ax, phi, 'Normalization', 'pdf'); hold(ax, 'on');
    x = linspace(pr(1), pr(2), 1000);
    plot(ax, x, pdf(x), 'LineWidth', 2);
    xlim(ax, xl); grid(ax, 'on');
    xlabel(ax, '$\phi$', 'Interpreter', 'latex'); ylabel(ax, 'Probability density function');
    legend(ax, {'Simulation', approx_name});
    title(ax, label, 'FontWeight', 'normal');

    [nmse, kl] = fit_errors(h, pdf, pr);
    fprintf('%-24s %10.4f %10.4f\n', label, nmse, kl);
end

out = fullfile(root, 'results');
if ~isfolder(out), mkdir(out); end
exportgraphics(fig, fullfile(out, 'fig2_phi_pdf_approximation.png'), 'Resolution', 200);

function [nmse, kl] = fit_errors(h, pdf, pr)
% NMSE and KL divergence between the normalized histogram and the pdf,
% evaluated at the bin centres and on zero-padded tails up to the pdf range.
w = h.BinWidth;  e = h.BinEdges;
r1 = linspace(pr(1), e(1) - w/2, 100);
r2 = e(1) + w/2 : w : e(end);
r3 = linspace(e(end) + w/2, pr(2), 100);
q = pdf([r1, r2, r3]);                          q = q / sum(q);
p = [zeros(1, 100), h.Values, zeros(1, 100)];  p = p / sum(p);
nmse = sum((q - p).^2) / sum((q - mean(q)).^2);
kl = sum(p .* log(p ./ q), 'omitnan');
end
