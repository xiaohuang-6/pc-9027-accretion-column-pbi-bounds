# PC-9027: Dynamics and Escaping Radiation of Supercritical Accretion Columns

## Result Summary (Honest Partial Result)

This package provides a rigorous **partial result** on `PC-009027` (`research_frontier`, `astrophysics`). The full open problem—predictive 3D, multi-frequency, polarization-dependent relativistic radiation-MHD modeling of supercritical neutron star accretion columns with resolved photon-bubble instability (PBI), nuclear reactions, neutrino losses, and non-LTE kinetics—remains open.

What is proved and certified here:

- **Theorems 1–2 (`solve.cpp` surrogate ODE):** Exact quartic equilibrium reduction, uniqueness (Descartes), universal height interval $(h_0, h_\infty) \subset (0.1823915805, 31.3647160076)$, global monotonicity, finite luminosity saturation ceiling $\lim_{r\to\infty} L^*(r, B) = 10 h_\infty(1+B^2) \in [313.6471600750, 313.6471600751](1+B^2)$, exact $r$- and $B$-independence of the $4\times 4$ Jacobian spectrum, and an exact-integer **global no-Hopf theorem** (all four Routh-Hurwitz determinants strictly positive on $[1/6, 32]$ via positive coefficients and Möbius mapping).
- **Theorem 3 (Stochastic forcing & HPC audit):** Exact AR(1) stationarity ($\mathcal{N}(0,1)$), exact lognormal moments ($\mathbb{E}[\xi] = 1$, $\operatorname{Var}(\xi) = e^{9/25}-1$), strict Jensen luminosity boost with certified homogenized equilibrium intervals, proof of $\Delta t \to 0$ non-convergence of fixed-$\rho=0.99$ forcing, and complete forensic audit of all 16,384 completed HPC trajectories (including local CPU ablations confirming a $-1.428\%$ transient bias at `r=7, B=0.2, T=100`, catastrophic cancellation in the naive one-pass `fracRms` formula, and $\sqrt{\Delta t}$ collapse of state fluctuations).
- **Theorem 4 (Continuum PBI & variable-opacity dispersion relation):** Complete Bilharz-Frank linear stability classification of `arXiv:2307.02410` Eq. (B3) (`eq:thetadisp`) and `arXiv:2109.01263` Eq. (A18) (`eq:dispersion_blaes`), proving universal no-stabilization for $\Theta_T = 0$, matching `arXiv:2109.01263` Eq. (A20) viscous cutoff $l_{\rm vis}$, uncovering an overlooked vertical **acoustic overstability for $\Theta_T < 0$** on $0 < K < K_+(M_0, |\Theta_T|)$, and proving a $4/3\times$ static-background energy-divergence consistency obstruction in `arXiv:2307.02410` Appendix B.
- **Theorem 5 (Classical magnetic Rosseland opacities):** Exact pointwise mode crossover at $x = x_{\rm ce}/\sqrt{3}$, universal strict positivity $\chi_{\rm eff} = 2\chi_{R\parallel} - \chi_{R\perp} > 0$, two-term large-$x_{\rm ce}$ asymptotics ($\Theta_T(\chi_{\rm eff}) \to 2^-$ vs $2^+$), and certified `flint.arb`/`acb.integral` bounds proving the crossing reversal $x_{\rm ce}^* \in [5.15, 5.16]$, peak $\chi_{\rm eff}(2.581) \in [1.946835, 1.946837]$, $\Theta_T(2) \in [-0.50300, -0.50298]$, and $\Theta_T(6) \in [2.40434, 2.40437]$.
- **Theorem 6 (Pairs, neutrinos, confinement, LTE):** Universal Landau-quantized Fermi-Dirac theorem proving $-1 < \Theta_\rho < 0$ under pair creation (which destabilizes purely vertical rapid-diffusion waves), certified magnetic-confinement threshold $B_{\rm conf} \in [2.51758889, 2.51758890]\times 10^{13} T_{10}^2\,\mathrm{G}$, comparison against `arXiv:2506.02288` Table 1 ($\dot M$ is $2$–$3$ orders of magnitude below the neutrino-pulsar regime of `arXiv:1801.04810`), and exact $\propto x_{\rm ce}^{-1}$ magnetic shift of the LTE thermalization depth $\tau_*$.

## Original HPC Dataset Provenance and Checksums

Because deterministic `gzip -9 -n` compression of all four raw JSON shards totals 22,449,563 bytes (above the 20 MB compact archive target), this package archives `hpc_summary.json.gz` (1,393,655 bytes, SHA-256 `735f43addedaf74a1c36838473e74dd1ee645cc91a8af9f08218e36f6b5e9239`), containing all 16,384 per-realization scalar summaries (19 columns each) plus 37 full 100-sample snapshots (`rep = 0` for all 8 cases and per-case extrema of `B`, `fracRms`, `meanL`, and `max(L)`).

Full checksums and byte counts of the four original raw HPC output shards (`failed = 0`, 4,096 realizations each, 16,384 total):

| Shard | Raw bytes | Raw SHA-256 | `gzip -9 -n` bytes | `gzip -9 -n` SHA-256 |
|---|---:|---|---:|---|
| `results_0.json` | 14,294,483 | `f8d001f2b83e64ff80cb3fe389178bd96d79473f6c74decb63475272fd36308a` | 4,336,293 | `1639200daca2e84ddb9e073b21428af679a0194cba9966b5ea0e48a3c1475c28` |
| `results_1.json` | 13,916,329 | `91bd078f531d30e27a72271abea7d08a9000dd4ae64b3e91981df73f453b83d4` | 5,683,340 | `45afd9d726a6a01d9c752964229b99888a532ca8f515f7d892726702c9c0a5f2` |
| `results_2.json` | 14,293,013 | `98a78a04afef7d38a1ee2b9aa2d57d22c1a54031e66676730fe0be3493723bed` | 6,223,947 | `a1d97029f0d4a6e8f1cbc1b6e7874863b79aeb00471abadf82589f2d98618663` |
| `results_3.json` | 13,917,796 | `5e758a7af71541c1c3d7b63f664f9a00ca8d6b3710958784ba7e793ecc631008` | 6,205,983 | `4821ad3d63ac642e4459bb8a8078d4dae74eabc69f732a505ee1b12981bb6eb3` |
| **Total** | **56,421,621** | — | **22,449,563** | — |

## Files

- `proof.md` — Full mathematical proofs, primary-source citations, outward-rounded bounds, and forensic audit.
- `solve.cpp` — Verbatim HPC solver source (`6,915` bytes, SHA-256 `86a3cd2ecdfbf149ba3e4c46275ddcad9a217bef7a09dcd5df12d0bc195a8beb`).
- `ablations.cpp` — C++17 source for the deterministic local CPU follow-up ablations.
- `ablations_data.json` — Generated ablation outputs (transient decay, Euler `dt` convergence, fixed-`rho` vs consistent-OU scaling).
- `hpc_summary.json.gz` — Deterministic `gzip -9` (`mtime=0`) lossless scalar summary of all 16,384 realizations plus 37 full 100-sample snapshots.
- `verify.py` — Independent symbolic, exact-rational, and outward-rounded `flint.arb`/`acb.integral` verifier with non-tautological tamper tests and hygiene/privacy checks.
- `verify.sh` — Deterministic shell runner executing `verify.py` twice and confirming byte-exact equality (`check_output.txt`).
- `candidate.json` — Structured submission metadata, overlap check counts, and checksums.
- `log.md` — Concise audit and discovery log.
- `check_output.txt` — Saved deterministic output of `sh verify.sh`.

## Reproduction

Requires Python 3 with `sympy`, `numpy`, and `python-flint` (`flint >= 0.9`). Run:

```sh
sh verify.sh
```

To regenerate `ablations_data.json` from scratch:

```sh
g++ -O3 -std=c++17 ablations.cpp -o ablations && ./ablations ablations_data.json
```

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
