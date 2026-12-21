# PC-9027 Audit and Discovery Log

## 1. Overlap and Data Discovery

- Located `PC-009027` (`PC-9027`, tier `research_frontier`, field `astrophysics`, status `partially_resolved`) with 4 completed HPC shards (`results_0.json`–`results_3.json`, 56,421,621 total raw bytes, 4,096 realizations each, `failed = 0`).
- Checked local `commons_contributions.json` snapshots:
  - Baseline data snapshot (354 problems, 1,575 solutions, 4 revisions, 1 review, 14 activity items): 0 hits for `PC-9027` / `PC-009027`.
  - Submission snapshot (427 problems, 1,767 solutions, 4 revisions, 1 review, 14 activity items): 0 hits for `PC-9027` / `PC-009027`.
- Checked live GitHub `OpenRSI-Foundation/physics-commons` (open + closed issues and PRs):
  - `9027`: 0 hits. `PC-9027`: 0 hits. `PC-009027`: 0 hits. `supercritical accretion`: 0 hits. `accretion column`: 0 hits.
  - `photon-bubble` / `photon bubble`: 4 hits (#16, #2322, #2342, #3151), all inspected and confirmed unrelated (QED electron mass operator in a crossed field and cosmology).
- Verified `submissions.json` contains 0 references to `9027`.

## 2. Primary Sources Inspected

Downloaded and directly inspected LaTeX sources of 12 arXiv papers: `2204.14185` (posed), `2506.02288` (progress, Table 1 and pair run), `2207.12312` (1D time-dependent column), `2307.02410` (magnetic opacity Appendix A and variable-opacity PBI Appendix B), `2510.25762` (steady-state polarized transfer), `2109.01263` (viscous PBI Appendix A), `2206.13759` and `2210.06616` (2D RRMHD columns), `1801.04810` (advective columns and neutrino losses), `1904.04604` (Landau-quantized electron-positron pairs), `2210.09995` (magnetized Rosseland/Planck opacities), and `2608.20876` (2026 SSR review).

Minor primary-source discrepancies noted explicitly in `proof.md`:
1. `arXiv:1904.04604` line 274 prints $B_{\rm crit} = m_e^2 c^2/(e\hbar)$ (missing one power of $c$; should be $c^3$).
2. `arXiv:1904.04604` line 305 prints the non-relativistic pair density prefactor as $1/\pi^2$ instead of $1/(\sqrt{2}\pi^{3/2})$ (ratio $\sqrt{\pi/2} \approx 1.253$).
3. `arXiv:2307.02410` Appendix A line 601 motivates replacing $\cos^2\theta$ by $1$ as producing the largest opacity "near $x_{\rm ce}=1$"; applying line 603's global proxy $2\chi_{R\parallel} - \chi_{R\perp}$ reverses that ordering for $x_{\rm ce} > x_{\rm ce}^* \in [5.15, 5.16]$.
4. `arXiv:2307.02410` Appendix B Eq. (B4) analyzes only $\Theta_T > 0$ at $k_x = 0$, missing the $\Theta_T < 0$ acoustic overstability on $0 < K < K_+(M_0, |\Theta_T|)$ and the $4/3\times$ static-background energy-divergence consistency obstruction.

## 3. HPC Audit and Local CPU Ablations

- Recompiled `solve.cpp` locally with `g++ -O3 -std=c++17 -fopenmp`: reproduced `9027.smoke2.json` identically and all 2,432 values of `rep = 0` across all 8 cases (`max_rel = 0.0`).
- Verified zero floor hits ($h \ge 0.404759 > 0.05$), zero matched-`B` mismatches across 2,048 replicate seeds, and exact `b = 1` vs `b = 0` Jensen signs ($\Delta \bar h_2 < 0$ in 8,192/8,192 pairs, $\Delta \bar L > 0$ in 7,715/8,192 pairs).
- Built and executed `ablations.cpp` -> `ablations_data.json`:
  - Confirmed $-1.428\%$ initial-transient bias at `r=7, B=0.2, T=100` (eliminated at $T = 400, 800$).
  - Confirmed clean $O(\Delta t)$ Euler convergence at fixed $T = 100$.
  - Caught catastrophic cancellation in `solve.cpp` line 140 one-pass `fracRms` (`2.60e-6` vs Welford `0` at `r=1, T=800`).
  - Confirmed $\sqrt{\Delta t}$ collapse of `rmsE` and `rmsH` under fixed $\rho = 0.99$ versus invariance under consistent OU scaling, with state means matching Theorem 3's homogenized `arb` equilibrium.
- Archived `hpc_summary.json.gz` (deterministic `gzip -9`, `mtime=0`, 1.39 MB) because full gzip of all four raw shards totals 22.45 MB.

## 4. Verification Discipline

- Used `sympy` for exact polynomial/symbolic identities, `Fraction` and integer Möbius transforms for positivity certificates, and `flint.arb`/`acb.integral` (50 decimal digits) with explicit closed-form tail bounds for all transcendental integrals.
- Verified every intermediate rational, integer, and outward-rounded decimal bound in `proof.md` inside `verify.py`.
- Implemented non-tautological tamper tests in `verify.py` routing mutated inputs directly through the production verification functions.
- Confirmed zero CRLF, zero trailing whitespace, zero draft markers, and zero private identifiers across all files (including decompressed `hpc_summary.json.gz`).
