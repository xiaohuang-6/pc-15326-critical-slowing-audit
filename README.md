# PC-15326: Audit, Repair, Exact Bounds, and 1D Fokker–Planck Verification

**Claim type:** `partial result` toward [PC-015326 · Dynamical prediction of critical proton cumulants in the Beam Energy Scan](https://openrsi.foundation/openrsi-physics/#commons/p/PC-0015326).

This package audits the 36,864-row 4-shard overdamped Langevin cooling archive (`archive/solve.cpp`, `archive/results_0..3.json.gz`, $V \in \{32, 64, 128, 256\}$), repairs `solve.cpp` into a portable, warning-free ISO C++17 solver and noise-free 1D Chang–Cooper Fokker–Planck verifier (`solve_fixed.cpp.gz`), proves and numerically certifies **Theorems 1–4**, and audits all accessible primary arXiv LaTeX sources (`2204.00639`, `2508.19237`, `2604.14110`, `2609.17363`).

> **Honest scope:** This does **not** solve full `PC-015326`. The archived model is a dimensionless, strictly convex ($U'' \ge 1/50$), non-conserved 1D sextic order-parameter toy system with no QCD equation of state, no 3D-Ising mapping, no $(3+1)$D relativistic hydrodynamic evolution of conserved densities, no four-point confluent correlator equations, and no maximum-entropy particlization with experimental cuts predicting proton factorial cumulants versus $\sqrt{s_{\mathrm{NN}}}$.

## Key Findings

1. **Theorem 1 (Strong convexity, quartic FSS, Binder bug, finite-$V$ $\kappa_4$ sign flip):** $U''(z) \ge a(x) \ge 1/50$ everywhere (0 Brascamp–Lieb violations across 384 $(x, V)$ pairs). At $x = 1/2$, $a\sqrt{V} \in [0.113, 0.321]$ sits in the pure-quartic FSS crossover with exact constants $U_4^*(0) = 1 - \Gamma(1/4)^4/(24\pi^2) = 0.270520128258\dots$ and $\chi/\sqrt{V} = 2\Gamma(3/4)/\Gamma(1/4) = 0.675978240067\dots$. Raw Binder `1 - M4/(3 M2^2)` commits an $O(1)$ error up to **`0.692644`** at $V = 256$ (diverging to $+2/3$ instead of $0$). Asymptotically ($V \to \infty$), **96/96** grid points have $V^3\kappa_4 > 0$ (inner sign-flip root $x_{\mathrm{flip}}^- = 0.496443373973\dots > 95/192$), yet finite-$V$ negative counts sweep `96, 58, 30, 18` for $V = 32, 64, 128, 256$, with `ix = 0` flipping at $V_{\mathrm{flip}} = 52.894005\dots$.
2. **Theorem 2 (EM bias, stability boundary, 4-way error decomposition):** Full bit-exact replay reproduces all 36,864 rows (`18,874,368` trajectories) to `4.999e-11` (`setprecision(11)` limit). Zero non-finite values and zero $\lambda\Delta t > 2$ steps occur ($\max\lvert z\rvert = 1.084140 < z_{\mathrm{basin}} = 2.0205155$, $\max(\lambda\Delta t) = 1.151766$, `19` steps exceed $\lambda\Delta t > 1$). Subtracting continuum FP lag, linear EM bias $\lambda\Delta t/(2 - \lambda\Delta t)$, and Bessel bias `-1/512 = -0.1953%` yields residual mean `+0.00077` and std `0.06374` (vs. theoretical $\sqrt{2/511} = 0.06256$).
3. **Theorem 3 (Closed-form $\tau_{\mathrm{eff}}$, Bakry–Émery contraction, asymmetric overshoot):** Exact closed-form $\tau_{\mathrm{eff}}$ matches the 256-step discrete sum to `4.299e-03`. Noise-free 1D Chang–Cooper Fokker–Planck PDE (mass conservation `<= 1.921e-14`) reveals a stark symmetry split: **`0 / 18,432`** overshoot points for $x < 0.5$ vs. **`8,671 / 18,432`** for $x > 0.5$ (peaking at `1.9031x` equilibrium at $V = 256$, witness `1.11672x` at `(79, 20, V=32)` vs. lag witness `0.63248x` at `(47, 80, V=32)`), driven by $h(u)$ crossing zero at $u_* = 1 - 4h(x)$.
4. **Theorem 4 (Model-class mismatch & primary-source LaTeX audit):** Proves exact Kawasaki $K(x)$ small-$x$ (`x^2 + 3x^4/5 - x^6/7 + x^8/15 + ...`) and large-$x$ (`3 pi x^3/8 + 1 - ...`) series, contrasts Model H ($\Gamma_H(0) = 0, z \approx 3$) and Model A ($z = 2$) against the archived $\log_2(V/16)$ non-conserved zero mode, verifies Stirling factorial-cumulant identities (`arXiv:2508.19237`), catches a **factor-of-2 omission** in `arXiv:2204.00639` `appendix_modelA.tex:L25` relative to `Eq. (eq:Gamma0)`, and logs `5` verbatim LaTeX typos.

## Verification

Requirements: Python 3 (`numpy`, `sympy`, `python-flint`) and `g++` (ISO C++17).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Expected output: all 7 gates `PASS`, `SUMMARY_JSON` matching `summary.json` byte-for-byte against `check_output.txt`, and `TAMPER_TESTS_REJECTED=14/14`.

## Archived Compute Configuration

The original 4-shard exploratory run executed `./solve 15326 <t> results_<t>.json` for `t = 0, 1, 2, 3` (`V = 32, 64, 128, 256`), 1 CPU node with 128 OpenMP threads per shard (`OMP_NUM_THREADS=128`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`). The original batch script and raw scheduler logs are omitted to avoid publishing cluster account and path metadata; lossless `gzip -9 -n` copies of `results_0..3.json` plus `solve.cpp`, `README.md`, and `problem.json` are verified via SHA-256 in `data/archive_manifest.json`.

## Contents

- `proof.md` — full proofs, tables, numerical certifications, and primary-source audit
- `log.md` — chronological engineering log including caught mistakes and refinements
- `solve_fixed.cpp.gz` — portable ISO C++17 repaired solver (`eq`, `fp`, `fp_trace`, `lin_ode`, `replay`)
- `verify.sh`, `verify.py` — standalone verifier and 14-case `--tamper` suite
- `summary.json`, `check_output.txt`, `manifest.json` — canonical outputs and file digests
- `data/` — `archive_manifest.json`, `theorem1_convexity_fss.json`, `theorem2_em_decomposition.json`, `theorem3_fp_dynamics.json`, `theorem4_model_mismatch_lit.json`
- `archive/` — original `solve.cpp`, `README.md`, `problem.json`, and lossless `results_0..3.json.gz`
- `trace/events.jsonl` — structured workflow trajectory
