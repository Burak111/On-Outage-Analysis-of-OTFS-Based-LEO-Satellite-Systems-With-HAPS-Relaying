%% quick_start.m
% Outage probability of the OTFS-based LEO satellite - HAPS - BS system for
% one configuration: analysis versus a short Monte Carlo run (a few seconds).

clear; close all; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
rng(1);

K = 16;  N = 8;  M = 8;             % transmit antennas, OTFS grid
ch   = channel_params('FHS');        % LEO-HAPS link: frequent heavy shadowing
m_rd = 8;                            % HAPS-BS link: Nakagami-m
snr_dB = 0:0.25:2;  snr = 10.^(snr_dB / 10);

% Analysis: Gaussian (first link) and Gamma (second link) approximations
P1 = outage_sr(snr, K, N, M, ch);
P2 = outage_nakagami(snr, N, M, m_rd);
P_e2e = P1 + P2 - P1 .* P2;

% Simulation
n_mc = 2e5;
Q1 = sim_outage(snr, sample_phi_sr(n_mc, K, N*M, ch));
Q2 = sim_outage(snr, sample_phi_nakagami(n_mc, N*M, m_rd));
Q_e2e = Q1 + Q2 - Q1 .* Q2;

fprintf('%10s %14s %14s\n', 'SNR (dB)', 'Analysis', 'Simulation');
fprintf('%10.2f %14.3e %14.3e\n', [snr_dB; P_e2e; Q_e2e]);

semilogy(snr_dB, P_e2e, 'LineWidth', 2); hold on; grid on;
semilogy(snr_dB, Q_e2e, 'kd', 'MarkerFaceColor', 'k');
xlabel('Average SNR (dB)'); ylabel('End-to-end outage probability');
legend('Analysis', 'Simulation'); ylim([1e-5 1]);
