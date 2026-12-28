# Literature review — Born geometry, weighted CHSH frustration, and Josephson/XY rings (28 Dec 2026)

Prepared by Antigravity (Gemini) for track `experiments/EPR_born_chsh` (`AGENTS.md` Rule 7, prediction P5 of `PREREG_BORN_OMEGA.md`).
Status of each text follows `docs/LITERATURE.md` (`FULL` / `ABSTRACT` / `SNIPPET` / `NOT OBTAINED`). No novelty is claimed where prior art exists.

## 1. Weighted Bell/CHSH inequalities and no-quantum-advantage thresholds
- **T. Lawson, N. Linden, S. Popescu**, *Biased nonlocal quantum games*, arXiv:1011.6245 (2010) [ABSTRACT + PDF SNIPPETS].
  Establishes the exact no-quantum-advantage boundary for the biased CHSH game with arbitrary distribution $P_{xy}$: $1/P_{00} + 1/P_{01} + 1/P_{10} - 1/P_{11} \le 0$ (and $p q \ge 1/2$ for product bias). Directly covers the 4-cycle series-resistance criterion (`1/w >= 1/u + 1/v + 1/t`). **Nothing new is claimed for the 4-cycle threshold itself.**
- **A. Dey, T. Pramanik, A. S. Majumdar**, *Fine-grained uncertainty relation and biased nonlocal games in bipartite and tripartite systems*, Phys. Rev. A 87, 012120 (2013) [ABSTRACT + SNIPPET].
  Extends biased nonlocal game analysis via fine-grained uncertainty relations to bipartite and tripartite scenarios.
- **S. L. Braunstein, C. M. Caves**, *Wringing out better Bell inequalities*, Ann. Phys. 202, 22–56 (1990) [SNIPPET]; **A. Cabello, J.-Å. Larsson, D. Rodríguez**, arXiv:0904.1033 (2009) [ABSTRACT]; **J.-Å. Larsson et al.**, arXiv:1706.06596 (2017) [ABSTRACT].
  Chained Bell inequalities on $2N$-cycles (Pearle–Braunstein–Caves), with equal-weight quantum bound $2N\cos(\pi/2N)$ vs classical bound $2N - 2$.
- **Mathlib** (`Mathlib/Algebra/Star/CHSH.lean`) [KNOWN IN REPO / CITED].
  Already formalizes the unweighted CHSH inequality and Tsirelson's bound $2\sqrt{2}$ in Lean 4 for $C^*$-algebras / involutive algebras.

## 2. Exclusivity graphs and Lovász theta body
- **A. Cabello, S. Severini, A. Winter**, *Graph-Theoretic Approach to Quantum Correlations*, Phys. Rev. Lett. 112, 040401 (2014), arXiv:1401.7081 (and earlier arXiv:1010.2163) [ABSTRACT + SNIPPETS].
  Establishes that classical, quantum, and no-signaling optima of exclusivity-graph correlation sums equal $\alpha(G)$, $\vartheta(G)$, and $\alpha^*(G)$ respectively. For CHSH, the 8-event exclusivity graph is isomorphic to the circulant / Möbius ladder $Ci_8[1,4]$ with $\alpha(Ci_8[1,4]) = 3$ and $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$.
- **S. Abramsky, A. Brandenburger**, *The sheaf-theoretic structure of non-locality and contextuality*, New J. Phys. 13, 113036 (2011) [CITED, NOT RE-READ HERE].

## 3. Born geometry and T-duality
- **L. Freidel, R. G. Leigh, D. Minic**, *Born Reciprocity in String Theory and the Nature of Spacetime*, Phys. Lett. B 730, 302 (2014), arXiv:1307.7080 [ABSTRACT + SNIPPETS]; *Quantum Gravity, Dynamical Phase Space and String Theory*, arXiv:1405.3949 (2014) [ABSTRACT].
  Introduces Born geometry $(\omega, \eta, H)$ unifying symplectic, neutral $O(d,d)$, and generalized Riemannian structures on a doubled space. Does not formalize discrete Bell/CHSH bounds or exclusivity graphs.

## 4. Frustrated XY rings and Josephson $\pi$-junction loops (Prediction P5 — Null Hypothesis Confirmed)
- **L. N. Bulaevskii, V. V. Kuzii, A. A. Sobyanin**, *Superconducting system with weak coupling to the current in the ground state*, JETP Lett. 25, 290 (1977) [CITED VIA SNIPPET in cond-mat/0312165]; **A. Bauer et al.**, *Spontaneous supercurrent induced by ferromagnetic $\pi$-junctions*, arXiv:cond-mat/0312165 (2003) [SNIPPETS].
- **T. P. Orlando et al.**, *Superconducting persistent-current qubit*, Phys. Rev. B 60, 15398 (1999) / **J. E. Mooij et al.**, Science 285, 1036 (1999) [STANDARD REFERENCE, NOT RE-READ IN FULL HERE].
- **Recent frustrated Josephson / XY literature**: *Probing XY phase transitions in a Josephson junction array with tunable frustration* (ResearchGate / cQED JJA, 2020/2026) [ABSTRACT]; **G. R. Frazier, C. Lelievre, Y. Li**, *Tunable Nonintegral Flux Trapping in Josephson Networks* (2026) [SUMMARY].

**Verdict on P5 (null hypothesis of novelty)**:
**CONFIRMED.** The $U(1)$ frustrated ring functional $S_w(\Phi) = \sum_{j=1}^{m-1} w_j \cos(\theta_j) + w_m \cos(\Phi - \sum \theta_j)$ is isomorphic to the Josephson free energy of an $m$-junction superconducting loop pierced by magnetic flux $\Phi$ (with Josephson inductances $L_j \propto 1/w_j$). In that literature, the $\Phi = \pi$ pitchfork bifurcation for spontaneous loop currents (non-collinear ground state) is the standard critical inductance criterion $\sum_{j \neq m} L_j > L_m$, i.e. $\sum_{j \neq m} 1/w_j > 1/w_m$ (giving $\alpha_c = 1/2$ for the 3-junction flux qubit and $\alpha_c = 1/(m-1)$ in general, hence $1/3$ for $m = 4$). For $\Phi \in (0, \pi)$, $\sin \Phi \neq 0$ drives a nonzero circulating current for any positive couplings.

## 5. Honest scope of originality
No novelty is claimed for:
- Unweighted CHSH and Tsirelson's bound $2\sqrt{2}$ (already in Mathlib `CHSH.lean`).
- The 4-cycle weighted threshold $1/w \ge 1/u + 1/v + 1/t$ (Lawson–Linden–Popescu 2010) or the $U(1)$ ring frustration threshold at $\Phi = \pi$ (Josephson $\pi$-ring / flux-qubit inductance criterion).

What is specific to `experiments/EPR_born_chsh` is:
1. A self-contained Lean 4 + Mathlib formalization unifying Born geometry $(\eta, \omega, H, J)$, the exact iff series-resistance threshold (`born_series_resistance_iff`, including necessity via rational stereographic projection without trigonometry), and the full CSW Lovász number certification $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$ via an explicit 4-square SOS dual certificate and explicit Born orthonormal representation.
2. The quantitative symplectic-floor elevation bound `born_symplectic_floor_raises_threshold` ($S_{(1,1,1,1/3)} \le 8/3 - \delta^4/6$, with exact $\delta^4$ scaling and rational non-vacuity witness $\delta = 3/5$).
