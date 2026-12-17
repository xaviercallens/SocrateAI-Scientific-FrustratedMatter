# P4 & P7 Preregistration: Bain-Path Landau Expansion and Conway-Sloane Quantizer Audit
Date: 2026-12-17. Author: AgoraSwarmHermes complex PR campaign (producer). Verifier: independent verifier required before any tier promotion (`AGENTS.md` Rule 4).
FOUNDATIONS ids used: `T4` (max-min = m.c.c.), `T5` (Pareto front = Bain arc), `T6` (first-order transitions along the Bain path for $a \ge 1$, no continuous detachment).
Literature anchor: Conway & Sloane, *Sphere Packings, Lattices and Groups* (SPLAG, Table 2.3) [L].

## Hypotheses
- **H-P4 (Bain-Path Duality & Landau Curvature [X])**: Along the covolume-1 BCT Bain arc $\gamma = c/a \in [1, \sqrt{2}]$ parameterized by the duality-odd order parameter $u = \ln(\gamma / 2^{1/4}) \in [-\frac{1}{4}\ln 2, +\frac{1}{4}\ln 2]$, the self-dual two-Gaussian lattice energy $w(u; a) = \frac{1}{2}[(\theta_{\Lambda(\gamma)}(a)-1) + (\theta_{\Lambda(\gamma)^*}(a)-1)]$ is strictly even ($|w(u;a) - w(-u;a)| < 10^{-30}$ in 50-digit arithmetic), has a negative quadratic Landau coefficient $c_2(a) < 0$ at small $a$ (e.g. $a = 6$, FCC/BCC lower than m.c.c.) and a positive quadratic coefficient $c_2(a) > 0$ above $a_c \approx 10.7445$ (e.g. $a = 16$, m.c.c. locally and globally minimizing among BCT lattices).
- **H-P7 (Quantizer Comparison [L]/[X])**: Among 3D covolume-1 cubic/BCT lattices, the exact dimensionless second moment $G(\Lambda)$ and covering radius $\rho_{\mathrm{cov}}(\Lambda)$ satisfy $G(\mathrm{BCC}) < G(\mathrm{m.c.c.}) < G(\mathrm{FCC}) < G(\mathrm{SC})$ and $\rho_{\mathrm{cov}}(\mathrm{BCC}) < \rho_{\mathrm{cov}}(\mathrm{m.c.c.}) < \rho_{\mathrm{cov}}(\mathrm{FCC}) < \rho_{\mathrm{cov}}(\mathrm{SC})$.

## Metric & Negative Controls
- **Metrics**: (1) 50-digit duality residual $|w(u;a) - w(-u;a)|$; (2) even quartic Landau fit $(c_0, c_2, c_4)$ and residual across $a \in \{6, 10, 12, 16\}$; (3) exact analytical $G(\Lambda)$ vs numerical Voronoi grid cross-check ($< 2 \times 10^{-4}$ discrepancy).
- **Planted Negative Controls**: (a) Reject non-positive/non-finite $\gamma$; (b) asymmetric perturbation $w(u) + \epsilon u$ must violate the even-symmetry tolerance; (c) swapped BCC/FCC quantizer values must fail ordering audit.
- **Kill Criterion**: Any $|w(u;a) - w(-u;a)| > 10^{-25}$ on the self-dual curve, or failure of $c_2(a)$ to flip sign across $a_c$, or $G(\mathrm{m.c.c.})$ falling outside $(G(\mathrm{BCC}), G(\mathrm{FCC}))$.
- **Scope Caveat (`AGENTS.md` Rules 5 & 6)**: All results are at $T = 0$ and restricted to lattices (no claim about non-lattice configurations or real metals).
