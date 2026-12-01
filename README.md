# On Outage Analysis of OTFS Based LEO-Satellite Systems With HAPS Relaying

[![IEEE FNWF 2024](https://img.shields.io/badge/IEEE%20FNWF-2024-00629B.svg)](https://doi.org/10.1109/FNWF63303.2024.11028736)
[![Honorable Mention Award](https://img.shields.io/badge/Award-Honorable%20Mention-gold.svg)](#citation)
[![arXiv](https://img.shields.io/badge/arXiv-2502.19984-b31b1b.svg)](https://arxiv.org/abs/2502.19984)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

MATLAB code for the analysis and simulation results of

> B. A. Çelebi, Ö. F. Akyol, S. Tedik Başaran, İ. Hökelek, and A. Görçin,
> **"On Outage Analysis of OTFS Based LEO-Satellite Systems With HAPS Relaying,"**
> in *Proc. IEEE Future Networks World Forum (FNWF)*, Dubai, UAE, 2024, pp. 260–265.
> [[IEEE Xplore]](https://doi.org/10.1109/FNWF63303.2024.11028736) [[arXiv]](https://arxiv.org/abs/2502.19984)
>
> 🏆 **Honorable Mention Award** at IEEE FNWF 2024.

<p align="center">
  <img src="docs/channel_hardening.gif" alt="As the OTFS grid grows, phi concentrates around its mean and the outage curve becomes steeper" width="100%">
</p>
<p align="center"><sub>As the OTFS grid N×M grows, the noise-enhancement factor φ<sub>sr</sub> concentrates around its mean,
the Gaussian approximation becomes tight, and the outage probability falls more steeply
(<code>examples/animate_channel_hardening.m</code>).</sub></p>

## Overview

A multi-antenna LEO satellite serves a base station through a high-altitude platform station (HAPS)
that acts as a decode-and-forward relay. Both hops use orthogonal time frequency space (OTFS)
modulation on an N×M delay-Doppler grid, which makes them robust to the large Doppler shifts of LEO
orbits. The satellite uses maximum-ratio transmission (MRT) over K antennas, and both receivers apply
zero-forcing equalization.

With zero-forcing, the SNR of hop *q* is $\gamma_q = \bar\gamma_q / \phi_q$. The noise-enhancement
factor is

$$
\phi_{sr} = \frac{1}{NM}\sum_{\ell=1}^{NM} \frac{1}{\sum_{k=1}^{K} |h_{k,\ell}|^2},
\qquad
\phi_{rd} = \frac{1}{NM}\sum_{\ell=1}^{NM} |g_\ell|^{-2}.
$$

- **LEO satellite → HAPS:** The channel is shadowed-Rician, with the frequent heavy shadowing (FHS)
  and Karasawa parameter sets. $\phi_{sr}$ is approximated as Gaussian (central limit theorem).
  Its mean $E[1/\rho]$ and variance $(E[1/\rho^2]-E[1/\rho]^2)/NM$ are known in closed form, with
  $\rho=\sum_k |h_k|^2$. The outage probability is then
  $P_{sr} = Q\big((\bar\gamma-\mu)/\sigma\big)$.
- **HAPS → BS:** The channel is Nakagami-m. $|g|^{-2}$ is inverse-gamma distributed, and $\phi_{rd}$
  is moment-matched to a Gamma distribution. The outage probability is then
  $P_{rd} = 1-\gamma\big(\alpha_G, \beta_G\bar\gamma\big)/\Gamma(\alpha_G)$.
- **End to end (DF relay):** $P_{out} = P_{sr} + P_{rd} - P_{sr}P_{rd}$ with threshold $\gamma_{th}=0$ dB.

## Repository structure

```
src/                                 Analytical expressions and Monte Carlo samplers
  channel_params.m                   Shadowed-Rician parameter sets (Table I): 'FHS', 'Karasawa'
  sr_inverse_moments.m               Closed-form E[1/rho], E[1/rho^2] of the MRT gain
  outage_sr.m                        First-link outage (Gaussian approximation)
  outage_nakagami.m                  Second-link outage (Gamma approximation)
  nakagami_gamma_params.m            Shape/rate of the Gamma approximation
  sample_phi_sr.m                    Monte Carlo samples of phi_sr (memory-bounded)
  sample_phi_nakagami.m              Monte Carlo samples of phi_rd
  sim_outage.m                       Empirical outage probability Pr(phi > SNR)
simulations/                         Scripts that reproduce the paper's results
  fig2_phi_pdf_approximation.m
  fig3a_outage_vs_antennas.m
  fig3b_outage_vs_otfs_size.m
  fig3c_outage_end_to_end.m
  table_phi_moments.m
examples/
  quick_start.m                      One configuration, analysis versus simulation (seconds)
  animate_channel_hardening.m        Creates docs/channel_hardening.gif
```

## Requirements

MATLAB R2020b or newer, without any additional toolboxes. The code was tested with R2024b.

## Quick start

```matlab
cd examples
quick_start
```

Minimal API usage:

```matlab
addpath('src');
ch  = channel_params('FHS');                 % LEO-HAPS link: frequent heavy shadowing
snr = 10.^((0:0.5:2)/10);                    % average SNR (linear)
P1  = outage_sr(snr, 16, 8, 8, ch);          % K = 16 antennas, N = M = 8
P2  = outage_nakagami(snr, 8, 8, 8);         % HAPS-BS link, Nakagami m = 8
P   = P1 + P2 - P1.*P2;                      % end-to-end outage probability
```

## Reproducing the figures

| Paper figure | Script | Notes |
|---|---|---|
| Fig. 2 (a)–(d): pdf of φ and its Gaussian / Gamma approximation, with NMSE and KL divergence | `fig2_phi_pdf_approximation.m` | about a minute |
| Fig. 3 (a): first-link outage vs. SNR for K = 4, 8, 16 (N = M = 8) | `fig3a_outage_vs_antennas.m` | 10⁷ Monte Carlo samples per curve |
| Fig. 3 (b): first-link outage vs. SNR for N = M = 4, 8, 16 (K = 16) | `fig3b_outage_vs_otfs_size.m` | 10⁷ samples per curve |
| Fig. 3 (c): end-to-end outage (FHS first hop, Nakagami m = 8 second hop) | `fig3c_outage_end_to_end.m` | 10⁷ samples per curve |
| Moments behind the Gaussian approximation (closed form vs. Monte Carlo) | `table_phi_moments.m` | seconds |

The Fig. 3 scripts use the paper's 10⁷ Monte Carlo samples per curve. Set `n_mc` to a smaller value
(for example `1e5`) for a quick run. Samples are generated in chunks, so memory use stays below about
1 GB even for K = 16 and N = M = 16. Figures are saved to `results/`.

## Results

<table>
  <tr>
    <td align="center"><img src="docs/fig3a.png" alt="Fig. 3(a)" width="100%"><br>
      <sub>Fig. 3(a): first-link outage for K = 4, 8, 16 under FHS and the Karasawa channel.</sub></td>
    <td align="center"><img src="docs/fig3c.png" alt="Fig. 3(c)" width="100%"><br>
      <sub>Fig. 3(c): end-to-end outage of the LEO–HAPS–BS system.</sub></td>
  </tr>
</table>

<p align="center"><img src="docs/fig2.png" alt="Fig. 2" width="85%"><br>
<sub>Fig. 2: histograms of φ and the Gaussian (first link) and Gamma (second link) approximations.
The fit improves as the number of antennas, the OTFS grid size, and the Nakagami parameter grow.</sub></p>

## Citation

```bibtex
@inproceedings{celebi2024outage,
  title     = {On Outage Analysis of {OTFS} Based {LEO}-Satellite Systems With {HAPS} Relaying},
  author    = {{\c{C}}elebi, Burak Ahmet and Akyol, {\"O}mer Faruk and Tedik Ba{\c{s}}aran, Semiha and
               H{\"o}kelek, {\.I}brahim and G{\"o}r{\c{c}}in, Ali},
  booktitle = {2024 IEEE Future Networks World Forum (FNWF)},
  pages     = {260--265},
  year      = {2024},
  doi       = {10.1109/FNWF63303.2024.11028736}
}
```

## License

The code is released under the [MIT License](LICENSE).
