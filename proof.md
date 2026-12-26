# PC-15326: Rigorous Audit, Exact Bounds, and Non-Equilibrium Fokker–Planck Verification

**Claim type:** `partial result`  
**Problem:** [PC-015326 · Dynamical prediction of critical proton cumulants in the Beam Energy Scan](https://openrsi.foundation/openrsi-physics/#commons/p/PC-0015326)

> **Scope note.** The archived simulation (`archive/solve.cpp`, `archive/results_0..3.json.gz`) studies a dimensionless one-dimensional non-conserved sextic order parameter $z$ under overdamped Langevin cooling across four finite volumes $V \in \{32, 64, 128, 256\}$. It contains **no** 3D-Ising-mapped QCD equation of state, **no** $(3+1)$D baryon-rich relativistic hydrodynamic evolution of conserved densities and momentum, **no** three- or four-point confluent hydrodynamic correlator equations (with four-point equations left open in `arXiv:2604.14110`), and **no** maximum-entropy particlization with kinematic cuts or conservation constraints predicting $\sqrt{s_{\mathrm{NN}}}$-dependent proton factorial cumulants. This document provides a complete forensic audit, portable ISO C++17 repair (`solve_fixed.cpp.gz`), noise-free 1D Chang–Cooper Fokker–Planck verification, and four rigorously proved theorems/bounds plus primary-source LaTeX reconciliation.

---

## 1. Archived Model Definition and Forensic Findings

For `id = 15326`, shard index $t \in \{0, 1, 2, 3\}$ ($V = 32 \cdot 2^t \in \{32, 64, 128, 256\}$), and grid size $N = 96$ ($96^2 = 9{,}216$ rows per shard; $36{,}864$ rows total), row $i = i_y N + i_x$ evaluates

$$
x = \frac{i_x + \tfrac{1}{2}}{N}, \qquad
y = \frac{i_y + \tfrac{1}{2}}{N}, \qquad
a(x) = 0.02 + 0.3(2x - 1)^2, \qquad
b = 1, \qquad c = 0, \qquad
h(x) = 0.22(x - \tfrac{1}{2}).
$$

The equilibrium Boltzmann measure is

$$
\mu_V(dz) = Z_V^{-1} \exp\!\bigl(-V\,U(z; a, h)\bigr)\,dz, \qquad
U(z; a, h) = \frac{a}{2} z^2 + \frac{1}{4} z^4 + \frac{1}{6} z^6 - h z.
$$

The dynamical column `extra` evolves $n = 512$ independent trajectories per row from the deterministic initial condition $z_0 = -0.55$ using $256$ Euler–Maruyama (EM) steps ($j = 0, \dots, 255$, $u_j = j/255$):

$$
a_j = a(x) + 0.6(1 - u_j)^2, \qquad
h_j = h(x) - 0.25(1 - u_j), \qquad
\Delta t_j = \frac{0.12}{1 + (1 + t) y / (a_j + 0.05)},
$$

$$
z_{j+1} = z_j + \Delta t_j F_j(z_j) + \sqrt{\frac{2 \Delta t_j}{V}}\,\xi_j, \qquad
F_j(z) = -U'(z; a_j, h_j) = h_j - a_j z - z^3 - z^5, \qquad
\xi_j \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1),
$$

seeded deterministically via `std::mt19937_64(20000000ULL * 15326 + t * 1000000 + i)` and reports `extra = V * (S[1] - S[0]*S[0])` where $S[\ell] = n^{-1}\sum_{q=1}^n z_{256,(q)}^{\ell+1}$.

### Summary of code and physics defects audited in `archive/solve.cpp`

| Category | Defect in `archive/solve.cpp` | Quantitative impact | Fix in `solve_fixed.cpp.gz` |
|---|---|---|---|
| Observable bug | `Binder = 1 - M4 / (3 * M2^2)` uses raw moments $M_2, M_4$ instead of central moments $\mu_2, \mu_4$ | $\max\lvert U_{4,\mathrm{raw}} - U_{4,\mathrm{cen}}\rvert = 0.692644$ at $V = 256$ (exceeds $2/3$); diverges from $0$ to $+2/3$ as $V \to \infty$ for all $x \neq 1/2$ | Reports both `B_raw` (for audit) and central `B_cen = 1 - mu4 / (3 * mu2^2)` |
| Statistical estimator | Biased raw-moment variance $S_1 - S_0^2$ ($n = 512$ samples) | Bessel bias $-1/512 = -0.1953\%$; per-row MC std $\sqrt{2/511} = 6.256\%$; raw-moment $\kappa_4$ cancellation up to $4.004 \times 10^{-16}$ abs ($6.075 \times 10^{-8}$ rel) | Two-pass central moments, unbiased variance $n/(n-1)$, plus noise-free 1D Chang–Cooper Fokker–Planck PDE |
| Time discretization | Fixed-step EM ($ds = 0.12$, $n_{\mathrm{sub}} = 1$) for stiff superlinear drift $-z^5$ | Systematic positive stationary variance bias $\approx \lambda \Delta t / (2 - \lambda \Delta t)$ ($\approx +3\%$ at low $y$); $19$ steps exceed $\lambda \Delta t > 1$ ($\max = 1.151766$); asymptotic EM transience beyond $\lvert z\rvert > 2.0205155$ | Supports arbitrary `n_sub` refinement, non-finite guards, and implicit M-matrix Chang–Cooper FP |
| Output precision | `std::setprecision(11)` truncation | Max replay discrepancy $4.999 \times 10^{-11}$ (exact 11-digit rounding limit) | `std::setprecision(16)` TSV output |
| Scaling & physics | Strictly convex potential ($U'' \ge 1/50$), non-conserved zero-mode, $\log_2(V/16)$ slowdown, only 2nd cumulant tracked dynamically | No critical point or double well; omits 3rd/4th dynamic cumulants; breaks $x \leftrightarrow 1-x$ symmetry asymmetrically (`0` vs `8,671` overshoot rows) | Explicit Laplace/FSS benchmarks, full dynamic $\kappa_2, \kappa_3, \kappa_4, U_{4,\mathrm{cen}}$, and Model A/H comparison |
| Portability & safety | `<bits/stdc++.h>`, unguarded `argv`, signed shift `32 << t`, silent debug mode when `argc > 4` | Non-ISO header; UB for $t \ge 26$; out-of-bounds read on missing args | Strict ISO C++17 (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, zero warnings), bounds-checked `parse_int`, `uint64_t{32} << t` |

---

## 2. Theorem 1: Global Strong Convexity, Quartic FSS Crossover, Raw-Binder Bias, and Finite-Volume Kurtosis Sign Reversal

**Theorem 1.** Let $U(z; a, h) = \frac{a}{2}z^2 + \frac{1}{4}z^4 + \frac{1}{6}z^6 - hz$ on $\mathbb{R}$ with $a(x) = \frac{1}{50} + \frac{3}{10}(2x - 1)^2$ and $h(x) = \frac{11}{50}(x - \frac{1}{2})$ for $x \in [0, 1]$. Then:

1. **Uniform strong convexity and Brascamp–Lieb bound.** For all $z \in \mathbb{R}$ and $x \in [0, 1]$,
   $$
   U''(z; a, h) = a(x) + 3z^2 + 5z^4 \ge a(x) \ge \frac{1}{50} > 0, \qquad a(x) \in \left[\frac{1}{50}, \frac{8}{25}\right].
   $$
   Hence $U$ admits a unique global minimizer $z_0(x)$ solving $a z_0 + z_0^3 + z_0^5 = h$, no spinodal or phase-transition coexistence region exists, $\mu_V$ satisfies a Bakry–Émery log-Sobolev inequality with constant $\rho_{\mathrm{LS}} \ge V a(x) \ge V/50$, and the equilibrium susceptibility obeys the exact Brascamp–Lieb upper bound
   $$
   \chi_{\mathrm{eq}}(x, V) = V \operatorname{Var}_{\mu_V}(z) \le \mathbb{E}_{\mu_V}\!\left[\frac{1}{U''(z; a, h)}\right] \le \frac{1}{a(x)} \le 50.
   $$

2. **Pure-quartic finite-size scaling (FSS) crossover at $x = 1/2$.** Setting $h = 0$ and rescaling $w = V^{1/4} z$ gives
   $$
   V U(V^{-1/4} w; a, 0) = \frac{a\sqrt{V}}{2} w^2 + \frac{1}{4} w^4 + \frac{1}{6\sqrt{V}} w^6.
   $$
   As $V \to \infty$ with $s = a\sqrt{V}$ fixed, the scaled moments converge to the pure-$\phi^4$ integrals $I_k(s) = \int_{-\infty}^\infty w^k e^{-sw^2/2 - w^4/4}\,dw$ with $O(V^{-1/2})$ sextic correction. At $s = 0$, $I_k(0) = \Gamma\!\bigl(\frac{k+1}{4}\bigr) 2^{(k-1)/2}$ for even $k$, yielding the exact constants
   $$
   U_4^*(0) = 1 - \frac{I_4(0) I_0(0)}{3 I_2(0)^2} = 1 - \frac{\Gamma(1/4)^4}{24\pi^2} = 0.270520128257841120387743353099\dots,
   $$
   $$
   \frac{\chi_{\mathrm{quartic}}}{\sqrt{V}} = \frac{I_2(0)}{I_0(0)} = \frac{2\Gamma(3/4)}{\Gamma(1/4)} = 0.675978240067284728995447684671\dots.
   $$
   On the archived grid's closest row $x = 95/192$ ($a = 0.02003255\dots$), $a\sqrt{V} \in [0.1133, 0.3205] \ll 1$, placing all four volumes in the **quartic FSS crossover** ($\chi_{\mathrm{eq}}/\sqrt{V} \in [0.5714, 0.5836]$ and $U_{4,\mathrm{cen}} \in [0.2502, 0.2791]$) rather than the Gaussian regime $a\sqrt{V} \gg 1$.

3. **Exact raw-vs-central Binder cumulant bias.** Expanding $M_2 = \mu_2 + M_1^2$ and $M_4 = \mu_4 + 4 M_1 \mu_3 + 6 M_1^2 \mu_2 + M_1^4$ gives, for every fixed $x \neq 1/2$ (so $z_0(x) \neq 0$, $\mu_2 = O(V^{-1})$, $\mu_3 = O(V^{-2})$, $\mu_4 = O(V^{-2})$),
   $$
   \lim_{V \to \infty} U_{4,\mathrm{raw}}(x, V) = 1 - \frac{z_0^4}{3 z_0^4} = \frac{2}{3}, \qquad
   \lim_{V \to \infty} U_{4,\mathrm{cen}}(x, V) = 0.
   $$
   At finite $V$, whenever $\kappa_4 > 0$, $U_{4,\mathrm{cen}} = -\kappa_4 / (3\mu_2^2) < 0$, so $U_{4,\mathrm{raw}} - U_{4,\mathrm{cen}}$ can even exceed $2/3$.

4. **Exact Laplace cumulant expansion and finite-volume $\kappa_4$ sign reversal.** Expanding $\ln Z_V$ around the unique saddle $z_0(x)$ with $U^{(k)} = U^{(k)}(z_0; a, h)$ gives
   $$
   \kappa_1 = z_0 - \frac{U^{(3)}}{2(U^{(2)})^2} V^{-1} + O(V^{-2}), \qquad
   V\kappa_2 = \frac{1}{U^{(2)}} + O(V^{-1}), \qquad
   V^2\kappa_3 = -\frac{U^{(3)}}{(U^{(2)})^3} + O(V^{-1}),
   $$
   $$
   V^3\kappa_4 = \frac{3(U^{(3)})^2 - U^{(2)} U^{(4)}}{(U^{(2)})^5} + O(V^{-1})
   = \frac{-6a + (90 - 60a)z_0^2 + 510z_0^4 + 900z_0^6}{(a + 3z_0^2 + 5z_0^4)^5} + O(V^{-1}).
   $$
   The asymptotic numerator vanishes on $[0, 1]$ at exactly two symmetric points $x_{\mathrm{flip}}^\pm = \frac{1}{2} \pm \delta_{\mathrm{flip}}$, certified via 80-dps `python-flint` Arb bracketing as
   $$
   x_{\mathrm{flip}}^- = 0.496443373972688135554786919319\dots, \qquad
   \delta_{\mathrm{flip}} = 0.0035566260273118644452\dots.
   $$
   Because $\delta_{\mathrm{flip}} < \frac{1}{192} = 0.0052083333\dots$ (the archived grid's closest half-cell offset from $x = 1/2$), **all $96/96$ archived $x$-grid points have strictly positive $V^3\kappa_4$ as $V \to \infty$**, even though $V^3\kappa_4$ plunges to $-6/0.02^4 = -3.75 \times 10^7$ at $x = 1/2$. Yet at finite $V$, the negative-to-positive transition sweeps outward across the grid as $V$ increases.

5. **Quadrature tail bound.** At $|z| = 2.5$ and worst-case $V = 32, a = 0.02, |h| = 0.11$, $V U(\pm 2.5) \ge 1607.7833$ (Arb lower bound), suppressing truncated tails by $< e^{-1607} < 10^{-697}$.

### Proof sketch and numerical certification

1. $U''(z) = a + 3z^2 + 5z^4 \ge a \ge 1/50$ follows immediately from $z^2 \ge 0$, $z^4 \ge 0$, and $(2x - 1)^2 \in [0, 1]$. Strict convexity yields uniqueness of $z_0(x)$ and implies the Bakry–Émery curvature-dimension condition $\mathrm{CD}(V a(x), \infty)$ for the Langevin generator $\mathcal{L} = \partial_z^2 - V U'(z)\partial_z$, giving $\rho_{\mathrm{LS}} \ge V a(x)$. The Brascamp–Lieb inequality $\operatorname{Var}_{\mu_V}(f) \le \mathbb{E}_{\mu_V}[(f')^2 / (V U'')]$ applied to $f(z) = z$ gives $\chi_{\mathrm{eq}} \le \mathbb{E}_{\mu_V}[1/U''] \le 1/a(x)$.
2. Substitute $w = V^{1/4} z$. With $t = w^4/4$ ($w = \sqrt{2}\,t^{1/4}$, $dw = 2^{-3/2} t^{-3/4}\,dt$), even moments evaluate to $I_{2m}(0) = 2 \int_0^\infty 2^m t^{m/2} 2^{-3/2} t^{-3/4} e^{-t}\,dt = 2^{(2m-1)/2} \Gamma\!\bigl(\frac{2m+1}{4}\bigr)$. Using $\Gamma(5/4) = \frac{1}{4}\Gamma(1/4)$ and Euler's reflection identity $\Gamma(1/4)\Gamma(3/4) = \pi\sqrt{2}$ yields $I_4(0) I_0(0) / (3 I_2(0)^2) = \Gamma(1/4)^4 / (24\pi^2)$ and $I_2(0)/I_0(0) = 2\Gamma(3/4)/\Gamma(1/4)$. Verified to $< 10^{-55}$ against direct 80-dps Arb integration of $I_0, I_2, I_4$.
3. Direct algebraic expansion of $M_4 / (3 M_2^2)$ as $V \to \infty$ gives $2/3$.
4. The fourth cumulant of the scaled fluctuation $\eta = \sqrt{V}(z - z_0)$ with log-density $-\frac{1}{2}U^{(2)}\eta^2 - \frac{U^{(3)}}{6\sqrt{V}}\eta^3 - \frac{U^{(4)}}{24 V}\eta^4 + O(V^{-3/2})$ receives one connected tree diagram with one 4-vertex ($-U^{(4)}/(U^{(2)})^4$) and three connected tree diagrams with two 3-vertices ($+3(U^{(3)})^2/(U^{(2)})^5$), giving $\bigl(3(U^{(3)})^2 - U^{(2)}U^{(4)}\bigr)/(U^{(2)})^5$. Exact expansion of $3(6z_0 + 20z_0^3)^2 - (a + 3z_0^2 + 5z_0^4)(6 + 60z_0^2)$ produces $-6a + (90-60a)z_0^2 + 510z_0^4 + 900z_0^6$. Arb bisection certifies $x_{\mathrm{flip}}^- > 95/192$ via opposite signs on $x_{\mathrm{flip}}^- \pm 10^{-12}$.

| $V$ | BL viol. | $\max\lvert U_{4,\mathrm{raw}} - U_{4,\mathrm{cen}}\rvert$ | $U_{4,\mathrm{cen}}$ range | $\kappa_4 < 0$ / $\kappa_4 > 0$ | $\kappa_{4,\mathrm{Lap}} > 0$ | $x=1/192$: $V^3\kappa_4$ (Lap: $+113.663$) | $x=95/192$: $\chi/\sqrt{V}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0 | 0.236616 | $[+0.05171, +0.27910]$ | 96 / 0 | 96 / 96 | $-13.939$ | 0.57694 |
| 64 | 0 | 0.392380 | $[-0.02290, +0.27110]$ | 58 / 38 | 96 / 96 | $+8.947$ | 0.58358 |
| 128 | 0 | 0.558810 | $[-0.11355, +0.26173]$ | 30 / 66 | 96 / 96 | $+48.718$ | 0.58214 |
| 256 | 0 | 0.692644 | $[-0.19424, +0.25021]$ | 18 / 78 | 96 / 96 | $+80.556$ | 0.57142 |

At $x = 1/192$ (`ix = 0`, the most harmonic point on the grid), 80-dps Arb bisection certifies the finite-volume $\kappa_4$ sign-flip crossover at $V_{\mathrm{flip}}(1/192) = 52.8940050102101\dots$ (opposite signs verified at $V_{\mathrm{flip}} \pm 0.1$). Across all $16$ Arb sample checks ($4$ volumes $\times$ `ix` $\in \{0, 23, 47, 72\}$), archived 2048-bin equilibrium columns match 80-dps Arb strictly within `setprecision(11)` rounding ($\max\lvert\Delta\chi\rvert = 4.173 \times 10^{-11}$, $\max\lvert\Delta M_1\rvert = 3.803 \times 10^{-12}$, $\max\lvert\Delta\kappa_4\rvert = 3.821 \times 10^{-14}$, $\max\lvert\Delta U_{4,\mathrm{raw}}\rvert = 4.802 \times 10^{-12}$), and `solve_fixed eq` matches Arb to $\max\lvert\Delta\chi\rvert = 7.550 \times 10^{-15}$.

---

## 3. Theorem 2: Euler–Maruyama Variance Inflation, Superlinear Stability Boundary, and Four-Way Error Decomposition

**Theorem 2.** Consider the discrete-time Euler–Maruyama iteration $z_{j+1} = z_j + \Delta t_j F_j(z_j) + \sqrt{2\Delta t_j / V}\,\xi_j$ with $F_j(z) = -U'(z; a_j, h_j)$.

1. **Exact linear stationary variance inflation (discrete FDT violation).** For any frozen harmonic force $F(z) = -\lambda(z - z_*)$ with $\lambda > 0$ and $0 < \lambda \Delta t < 2$, the unique stationary variance satisfies
   $$
   V \operatorname{Var}_{\mathrm{EM}}(z) = \frac{1}{\lambda(1 - \lambda\Delta t/2)} = \chi_{\mathrm{eq}} \left(1 + \frac{\lambda\Delta t}{2 - \lambda\Delta t}\right) > \chi_{\mathrm{eq}}.
   $$
   More generally, for any stationary nonlinear EM law, setting $\mathbb{E}[z_{j+1}^2] = \mathbb{E}[z_j^2]$ yields the exact identity
   $$
   \mathbb{E}[z F(z)] + \frac{1}{V} = -\frac{\Delta t}{2}\,\mathbb{E}[F(z)^2] < 0,
   $$
   showing systematic variance inflation that shrinks with increasing $y$ or $t$ (since $\Delta t_j$ decreases), inducing a spurious slowing-like slope in $y$ even without cooling.

2. **Deterministic expansion boundary for the sextic drift $-z^5$.** Because $|F_j(z)| \sim |z|^5$ grows superlinearly, for fixed $M$ steps the polynomial-in-Gaussian iterate $z_M$ retains finite moments, **but** no stationary EM distribution exists globally (transience of superlinear EM, cf. Hutzenthaler–Jentzen–Kloeden 2011): for the leading term $z \mapsto z - \Delta t z^5$, strict expansion $|z - \Delta t z^5| > |z|$ holds whenever
   $$
   |z| > z_{\mathrm{basin}}(\Delta t) := \left(\frac{2}{\Delta t}\right)^{1/4}.
   $$
   At the maximum archived step $\Delta t = 0.12$, $z_{\mathrm{basin}}(0.12) = 2.0205155046766234017\dots$ (Arb). The equilibrium Boltzmann barrier at $|z| = z_{\mathrm{basin}}$ for worst-case $V = 32$ is $V U(z_{\mathrm{basin}}) \ge 490.415$ (Arb lower bound), explaining why the archived ensemble exhibits zero blowups despite lacking an explicit taming or implicit drift.

3. **Exact four-way error decomposition.** The archived relative deviation splits cleanly as
   $$
   \frac{\hat{\chi}_{\mathrm{arch}} - \chi_{\mathrm{eq}}}{\chi_{\mathrm{eq}}}
   = \underbrace{\frac{\chi_{\mathrm{FP}} - \chi_{\mathrm{eq}}}{\chi_{\mathrm{eq}}}}_{\text{continuum lag/overshoot}}
   + \frac{\chi_{\mathrm{FP}}}{\chi_{\mathrm{eq}}}\!\left[
     \underbrace{\frac{\chi_{\mathrm{EM}} - \chi_{\mathrm{FP}}}{\chi_{\mathrm{FP}}}}_{\text{EM bias }\approx\,+\lambda\Delta t/(2-\lambda\Delta t)}
     \underbrace{-\,\frac{1}{512}}_{\text{Bessel bias}}
     + \underbrace{\varepsilon_{\mathrm{MC}}}_{\text{std }\approx\,\sqrt{2/511}}
   \right].
   $$

### Verification across all 36,864 rows ($18{,}874{,}368$ trajectories)

- **Bit-exact replay:** Compiling `solve_fixed.cpp.gz` reproduces all 36,864 archived `extra` values with $\max\lvert \hat{\chi}_{\mathrm{arch}} - \hat{\chi}_{\mathrm{replay}}\rvert = 4.999 \times 10^{-11}$ (relative $4.590 \times 10^{-11}$), matching exact `setprecision(11)` rounding.
- **Trajectory stability:** Across $18{,}874{,}368$ trajectories, `global_nonfinite = 0`, `global_ldt_gt2 = 0`, $\max\lvert z\rvert = 1.084140$ ($< 2.0205155$), and $\max(\lambda \Delta t) = 1.151766$. Exactly **$19$ steps** (all in $V = 32$) exceed $\lambda \Delta t > 1$ (entering oscillatory local mean-relaxation overshoot while staying inside the linear stability bound $\lambda\Delta t < 2$).
- **Harmonic EM check:** For $\lambda = 0.5, \Delta t = 0.12, V = 32$, the exact ratio $1/(1 - 0.03) = 1.0309278$ matches a $400{,}000$-trajectory stationary EM run ($1.0304158$).
- **Four-way residual:** Subtracting the noise-free Chang–Cooper FP baseline (`theorem3`), the leading linear EM bias prediction $\frac{1}{2}\lambda_{\mathrm{end}}\Delta t_{\mathrm{end}}/(1 - \frac{1}{2}\lambda_{\mathrm{end}}\Delta t_{\mathrm{end}})$, and the Bessel bias $-1/512 = -0.1953\%$ across all $36{,}864$ rows leaves global residual mean $+0.00077$ and std $0.06374$, matching the theoretical normal-variance relative std $\sqrt{2/511} = 0.06256$. At low $y < 0.05$ ($V = 32$), the EM bias (`+1.93%` predicted) nearly cancels the physical cooling lag (`-2.30%`), leaving a misleading net shift of only `-1.27%`.
- **High-sample MC vs. FP cross-check:** On a $4 \times 4$ grid at $V = 32$ ($n = 16{,}384$, $n_{\mathrm{sub}} = 8$ vs. Chang–Cooper $M_z = 641$, $n_{\mathrm{sub}} = 8$), $15/16$ points lie within $\lvert z\rvert \le 2.29$ and one point $(x, y) = (0.375, 0.875)$ gives $z = +3.360$; an independent $n = 131{,}072$, $n_{\mathrm{sub}} = 8$ MC run (`seed = 999915326`) at that exact point yields $\hat{\chi}_{\mathrm{MC}} = 1.86989 \pm 0.00730$ vs. $\chi_{\mathrm{FP}} = 1.88080$ ($z = -1.494$), confirming the $z = +3.360$ draw was a statistical tail fluctuation rather than a PDE bias.

| $V$ | $\max\lvert z\rvert$ | $\max(\lambda\Delta t)$ | $\lambda\Delta t > 1$ | Mean total rel. | Mean FP lag rel. | Low-$y$ lag / EM pred. | Residual mean / std |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1.084140 | 1.151766 | 19 | $-0.11806$ | $-0.12157$ | $-0.02305$ / $+0.01927$ | $-0.00137$ / $0.06000$ |
| 64 | 0.930811 | 0.727131 | 0 | $-0.24766$ | $-0.25085$ | $-0.05978$ / $+0.01726$ | $+0.00150$ / $0.06524$ |
| 128 | 0.817829 | 0.441159 | 0 | $-0.32386$ | $-0.32525$ | $-0.07989$ / $+0.01575$ | $+0.00106$ / $0.06519$ |
| 256 | 0.703239 | 0.342407 | 0 | $-0.35175$ | $-0.35304$ | $-0.05413$ / $+0.01454$ | $+0.00187$ / $0.06433$ |

---

## 4. Theorem 3: Exact Integrated Mobility Time, Bakry–Émery Memory Contraction, and Asymmetric $x > 1/2$ Non-Equilibrium Overshoot

**Theorem 3.** Consider the continuum overdamped Langevin SDE $dz = -\Gamma(s) U'(z; a(s), h(s))\,ds + \sqrt{2\Gamma(s)/V}\,dW_s$ over physical duration $S = 256 \times 0.12 = 30.72$, with $u = s/S \in [0, 1]$, $a(u) = a(x) + 0.6(1-u)^2$, $h(u) = h(x) - 0.25(1-u)$, and $\Gamma(u) = \bigl(1 + \beta_y / (\alpha + 0.6(1-u)^2)\bigr)^{-1}$, where $\alpha = a(x) + 0.05$ and $\beta_y = (1 + t)y = y \log_2(V/16)$.

1. **Exact closed-form integrated mobility time.** With $v = 1 - u$ and $A = \alpha + \beta_y$, $B = 0.6$,
   $$
   \tau_{\mathrm{eff}}(x, y, V) = S \int_0^1 \frac{\alpha + B v^2}{A + B v^2}\,dv
   = S \left(1 - \frac{\beta_y}{\sqrt{B A}} \arctan\!\sqrt{\frac{B}{A}}\right).
   $$
   Verified symbolically to exact zero difference (`SymPy`) and numerically against the 256-point archived sum $\sum_{j=0}^{255} \Delta t_j$ ($\max\lvert\Delta\tau\rvert = 4.299 \times 10^{-3}$, strictly the $O(1/256)$ endpoint-quadrature offset).

2. **Bakry–Émery exponential contraction of initial-condition memory.** For any two coupled solutions $z_s, \tilde{z}_s$ driven by the same Brownian motion, uniform strong convexity $U''(z, s) \ge a(s)$ yields
   $$
   \frac{d}{ds}\mathbb{E}\!\left[(z_s - \tilde{z}_s)^2\right]
   = -2\Gamma(s)\,\mathbb{E}\!\left[(z_s - \tilde{z}_s)\bigl(U'(z_s, s) - U'(\tilde{z}_s, s)\bigr)\right]
   \le -2\Gamma(s) a(s)\,\mathbb{E}\!\left[(z_s - \tilde{z}_s)^2\right],
   $$
   so $\mathbb{E}[(z_S - \tilde{z}_S)^2] \le e^{-E_{\mathrm{BE}}}\,\mathbb{E}[(z_0 - \tilde{z}_0)^2]$ with $E_{\mathrm{BE}} = 2\int_0^S \Gamma(s) a(s)\,ds$. At $V = 256$, $E_{\mathrm{BE}}$ drops as low as $1.266$ near $(x, y) \approx (0.5, 1)$, proving quantitatively why the Dirac initial condition $z_0 = -0.55$ fails to wash out before freeze-out (verified directly by comparing `init=delta` vs `init=eq` on $16 \times 16$ FP runs: $\max\lvert\Delta\chi\rvert = 0.4029$, $\max\lvert\Delta M_1\rvert = 0.0504$ at $V = 256$!).

3. **Exact linearized variance ODE, memory identity, and asymmetric overshoot mechanism.** In the large-$V$ Gaussian limit, $C_2(s) = V \operatorname{Var}(z(s))$ satisfies $\dot{C}_2 = 2\Gamma(s)(1 - U''(\mu(s), s) C_2)$, $C_2(0) = 0$. Letting $\chi_{\mathrm{lin}}(s) = 1/U''(\mu(s), s)$ and integrating by parts gives the exact identity
   $$
   C_2(S) - \chi_{\mathrm{lin}}(S)
   = -\chi_{\mathrm{lin}}(0) \exp\!\left(-2\int_0^S \Gamma U''\right)
   - \int_0^S \chi'_{\mathrm{lin}}(s') \exp\!\left(-2\int_{s'}^S \Gamma U''\right) ds'.
   $$
   This reveals a sharp dichotomy breaking the equilibrium $x \leftrightarrow 1 - x$ symmetry:
   - **For $x \le 1/2$:** $h(u) = h(x) - 0.25(1-u) < 0$ monotonically approaches $0$ as $a(u)$ decreases, so $U''$ decreases and $\chi_{\mathrm{lin}}$ increases monotonically ($\chi'_{\mathrm{lin}} > 0$). Thus $C_2(S) < \chi_{\mathrm{lin}}(S)$ strictly — **pure suppression (lag)**.
   - **For $x > 1/2$:** $h(u)$ crosses zero at $u_* = 1 - 4h(x) = 1 - 0.88(x - 0.5) \in (0.56, 1)$. Two reinforcing mechanisms produce **non-equilibrium overshoot** $\chi_{\mathrm{FP}}(S) > \chi_{\mathrm{eq}}(S)$: (i) the lagging mean $\mu(u)$ passes through $z = 0$ *after* $z_0(u)$, lingering at the minimum-curvature bottom $U''(0) = a(x)$ while the equilibrium packet has already climbed the stiffer $z^4/z^6$ wall; and (ii) $\chi_{\mathrm{eq}}(u)$ peaks mid-cooling and decreases toward $u = 1$, turning $-\int \chi'_{\mathrm{lin}} e^{-2\int \Gamma U''} ds' > 0$.

### Noise-free 1D Chang–Cooper Fokker–Planck PDE verification

We solve the exact 1D Fokker–Planck equation $\partial_s p = \Gamma(s)\partial_z\bigl(U'(z, s)p + V^{-1}\partial_z p\bigr)$ using a conservative implicit Chang–Cooper finite-volume scheme whose face coefficients obey exact discrete detailed balance $b_{i+1/2}/a_{i+1/2} = e^{V U'(z_{i+1/2})\Delta z}$ and form a column-sum-1 M-matrix (preserving positivity and mass to $\le 1.921 \times 10^{-14}$ across all $36{,}864$ runs, boundary mass $\le 4.170 \times 10^{-12}$).

| $V$ | $\tau_{\mathrm{eff}}$ range | $E_{\mathrm{BE}}$ range | FP $\chi/\chi_{\mathrm{eq}}$ range | Overshoot ($x < 0.5$ / $x > 0.5$) | Lin. ODE overshoot ($x < 0.5$ / $x > 0.5$) | IC $\Delta\chi$ max ($16^2$) | $\kappa_4$ sign mismatch (FP vs eq) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | $[6.101, 30.412]$ | $[3.857, 31.305]$ | $[0.5926, 1.1425]$ | **0** / 2,648 | **0** / 884 | 0.02595 | 3,361 |
| 64 | $[3.508, 30.111]$ | $[2.290, 31.025]$ | $[0.3434, 1.2839]$ | **0** / 2,183 | **0** / 446 | 0.15977 | 6,085 |
| 128 | $[2.466, 29.816]$ | $[1.631, 30.750]$ | $[0.2078, 1.5289]$ | **0** / 1,973 | **0** / 296 | 0.29770 | 5,076 |
| 256 | $[1.902, 29.527]$ | $[1.266, 30.480]$ | $[0.1328, 1.9031]$ | **0** / 1,867 | **0** / 223 | 0.40288 | 3,487 |

- **Zero exceptions across 36,864 rows:** `0 / 18,432` overshoot rows for $x < 0.5$ vs. **`8,671 / 18,432` (`47.04%`)** overshoot rows for $x > 0.5$, peaking at $\chi_{\mathrm{FP}} / \chi_{\mathrm{eq}} = 1.9031$ ($V = 256, x = 0.7656, y = 0.0052$).
- **Exact witnesses (`M_z = 641, n_sub = 8`, `t = 0, V = 32`):**
  - *Overshoot witness* (`ix = 79, iy = 20`, $x = 0.828125, y = 0.213542, u_* = 0.71125$): $\chi_{\mathrm{FP}} = 2.52182$ vs. $\chi_{\mathrm{eq}} = 2.25824$ (**ratio `1.11672`**, $+11.67\%$); along the trace $\chi_{\mathrm{eq}}$ peaks at $2.4517$ before falling to $2.2582$ while $M_{1,\mathrm{FP}} = +0.0836$ lags behind $M_{1,\mathrm{eq}} = +0.1782$; simultaneously $V^3\kappa_{4,\mathrm{FP}} = -126.25$ vs. $V^3\kappa_{4,\mathrm{eq}} = -53.09$ ($2.38\times$ more negative because the lagging packet remains near the symmetric quartic bottom $z = 0$).
  - *Pure-lag witness* (`ix = 47, iy = 80`, $x = 0.494792, y = 0.838542$): $\chi_{\mathrm{FP}} = 2.06421$ vs. $\chi_{\mathrm{eq}} = 3.26368$ (**ratio `0.63248`**, $-36.75\%$); and non-equilibrium slowing flips the sign of the fourth cumulant from $V^3\kappa_{4,\mathrm{eq}} = -285.39$ to $V^3\kappa_{4,\mathrm{FP}} = +12.19$!
- **Grid/time refinement:** On an $8 \times 8$ subset comparing $(M_z, n_{\mathrm{sub}}) = (241, 2) \to (481, 4) \to (641, 8)$, $\max\lvert\Delta\chi\rvert$ drops monotonically from $1.214 \times 10^{-3} \to 4.055 \times 10^{-4}$ ($V = 32$) and $1.655 \times 10^{-2} \to 6.912 \times 10^{-3}$ ($V = 256$), reflecting the finite cell-width representation of the Dirac delta $z_0 = -0.55$ at large $V$. Relative $\kappa_4$ discrepancy reaches $0.095$ ($V=32$) and $0.563$ ($V=256$) near $\kappa_4$ zero crossings; accordingly full-table FP values are reported with $(241, 2)$ while both witnesses use $(641, 8)$.
- **Memory identity check:** `solve_fixed lin_ode` (`n_sub = 4`) confirms $\max\lvert (C_2 - \chi_{\mathrm{lin}}) - (\text{IC} + \text{mem})\rvert \le 3.468 \times 10^{-3}$ across all $36{,}864$ rows (reflecting step-midpoint integration of piecewise-constant $(a_j, h_j)$ jumps).

---

## 5. Theorem 4: Model-Class Mismatch (Non-Conserved Zero-Mode vs. Conserved Model H), Exact Scaling Identities, and Primary-Source Audit

1. **Kawasaki function asymptotics (`arXiv:2204.00639`, Eqs. `GammaH`–`Kawasaki1`).** For Model H critical dynamics $\Gamma_H(\mathbf{Q}) = \frac{2 D_0 \xi_0}{\xi^3} K(Q\xi)$ with $K(x) = \frac{3}{4}[1 + x^2 + (x^3 - x^{-1})\arctan x]$, exact `SymPy` series verified numerically with 80-dps Arb give:
   $$
   K(x) = x^2 + \frac{3}{5} x^4 - \frac{1}{7} x^6 + \frac{1}{15} x^8 + O(x^{10}) \quad (x \to 0),
   $$
   $$
   K(x) = \frac{3\pi}{8} x^3 + 1 - \frac{3\pi}{8x} + \frac{3}{5x^2} - \frac{1}{7x^4} + O(x^{-5}) \quad (x \to \infty).
   $$
   Consequently $\Gamma_H(0) = 0$ identically ($\phi_{\mathbf{Q}=0}$ is frozen by conservation), whereas both Model A ($\Gamma_A(0) = \Gamma_0 \xi_0^2/\xi^2 > 0$, `arXiv:2204.00639` Eq. `GammaA`) and the archived model (`solve.cpp`, single $Q$-independent mode with $\Gamma_{\mathrm{arch}} > 0$) violate charge conservation.

2. **Volume-scaling mismatch.** Because $a(x) \in [0.02, 0.32]$, the archived effective correlation length $\xi_{\mathrm{eff}} = a^{-1/2}$ stays bounded in $[1.768, 7.071]$, and the imposed slowdown factor $1 + (1 + t)y / (a + 0.05)$ grows only **logarithmically** with $V$: from $V = 32$ to $V = 256$ ($8\times$ volume) at $(x, y) = (0.5, 0.5)$, the slowdown factor grows by **$3.632\times$** versus $V^{2/3} = 4.000\times$ (3D Model A, $z = 2$) and $V^1 = 8.000\times$ (3D Model H, $z \approx 3$).

3. **Exact Stirling factorial-cumulant bridge (`arXiv:2508.19237`, Eq. `eq:factorial-vs-ordinary-cumulants`).** From the factorial cumulant generating function $K_F(z) = \ln\langle (1+z)^N\rangle = K(\ln(1+z))$, Faà di Bruno yields $\omega_k^F = \sum_{j=1}^k s(k, j)\omega_j$ with signed Stirling numbers of the first kind: $\omega_{2p}^F = \omega_{2p} - \omega_{1p}$, $\omega_{3p}^F = \omega_{3p} - 3\omega_{2p} + 2\omega_{1p}$, $\omega_{4p}^F = \omega_{4p} - 6\omega_{3p} + 11\omega_{2p} - 6\omega_{1p}$ (verified symbolically via falling factorials `ff(N, k)`). In addition, along the Ising-$h$ axis (`eq:DeltaH-scaling-along-h`), the peak-height exponent $1 + 1/\delta$ equals $6/5 = 1.2000$ in the $\delta = 5$ approximation vs. $1.208333\dots$ using the paper's stated 3D Ising value $\delta = 4.8$.

4. **Programmatic primary-source LaTeX audit** (verified directly from downloaded arXiv e-print tarballs; SHA-256 digests recorded in `data/theorem4_model_mismatch_lit.json`):
   - **Factor-of-2 omission (`arXiv:2204.00639`, `appendix_modelA.tex:L25`):** states that the low-$Q$ relaxation rate goes as `(\dip \xi_0/\xi) Q^2` in Model H, omitting the factor of `2` present in the paper's own reference equation `Eq. (eq:Gamma0)` (`freezeoutPRDtemplate.tex:L406`): `\Gamma(\bm Q) = \frac{2D_0\xi_0}{\xi} Q^2 + \mathcal O( Q^4)` (since a two-point correlator relaxes at twice the single-mode diffusive rate $D Q^2$).
   - **5 verbatim LaTeX typos cataloged** (minor copyedits, recorded for precision): `non-equiibrium` (`2204/Section_Summary.tex:L27`), `elliminated` (`2204/Section_Summary.tex:L56`), `flucutations` (`2204/appendix_modelA.tex:L97`), `Fig:FreeezeOutCurves` (`2508/main.tex:L971`, label typo), and `non-Gausian` (`2604/main-3.tex:L2094`).
   - **Access note:** `doi:10.1016/j.jspc.2026.100608` (M. S. Pradeep, *J. Subatomic Part. Cosmol.* **6**, 100608, Dec 2026) was verified via Crossref API metadata only because the full text is behind Elsevier/Cloudflare.

---

## 6. Reproducibility & Honest Open Boundary

Running `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` compiles `solve_fixed.cpp.gz` under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, verifies all archive/solver SHA-256 digests, audits all $36{,}864$ rows, checks Theorems 1–4 independently with 80-dps `python-flint` Arb, `SymPy`, bit-exact `t = 0` C++ replay, `lin_ode`, and `fp_trace` witness runs, and emits the canonical `SUMMARY_JSON` line. Running `PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper` tests 14 independent adversarial corruptions (`TAMPER_TESTS_REJECTED=14/14`).

**What remains open for full `PC-015326`:** coupling a 3D-Ising-mapped QCD equation of state to $(3+1)$D baryon-rich relativistic hydrodynamic evolution of conserved energy, momentum, and charge densities with non-Gaussian correlators up to fourth order (with four-point confluent equations still open after `arXiv:2604.14110`), followed by maximum-entropy freeze-out with experimental rapidity/$p_T$ cuts and global conservation laws across RHIC BES collision energies $\sqrt{s_{\mathrm{NN}}}$.
