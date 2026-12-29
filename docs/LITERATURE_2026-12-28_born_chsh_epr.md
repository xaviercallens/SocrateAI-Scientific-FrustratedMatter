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
- **B. S. Tsirelson** (Lett. Math. Phys. 4, 93, 1980; J. Sov. Math. 36, 557, 1987), **L. J. Landau** (Phys. Lett. A 120, 54, 1987; Found. Phys. 18, 449–460, 1988), **Ll. Masanes**, *Necessary and sufficient condition for quantum-generated correlations*, arXiv:quant-ph/0309137 (2003) [CITED VIA SNIPPETS].
  Establishes the exact Tsirelson–Landau–Masanes (TLM) boundary of the `(2,2,2)` quantum correlator set (`|c00 c01 - c10 c11| <= sqrt((1 - c00^2)(1 - c01^2)) + sqrt((1 - c10^2)(1 - c11^2))`, equivalently $\arcsin E_{00} + \arcsin E_{01} + \arcsin E_{10} - \arcsin E_{11} = \pi$).
- **T. Le, C. Meroni, B. Sturmfels, R. F. Werner, T. Ziegler**, *Quantum Correlations in the Minimal Scenario*, Quantum 7, 947 (2023), arXiv:2111.06270 [ABSTRACT + SNIPPETS]; **V. Barizien, J.-D. Bancal**, *Extremal Tsirelson inequalities*, Phys. Rev. Lett. 133, 010201 (2024), arXiv:2401.12791 [ABSTRACT + SNIPPETS]; *Quantum nonlocality determined by fine-grained uncertainty relations*, Phys. Rev. A 109, 022408 (2024) [ABSTRACT + SNIPPETS]; *No-Disturbance-without-Uncertainty generates the quantum set in the minimal scenario*, arXiv:2610.08749 (2026) [ABSTRACT + SNIPPETS]; *Bounding single-copy information causality violations*, arXiv:2610.32783 (2026) [SNIPPETS].
  Modern structural characterizations of the minimal `(2,2,2)` quantum correlator body (pushout, self-duality, FGUR, NDWU, single-copy IC recovering TLM).
- **E. Woodhead, A. Acín, S. Pironio**, *Device-independent quantum key distribution with asymmetric CHSH inequalities*, Quantum 5, 443 (2021) [SNIPPETS]; **M. Sekatski et al.**, *Device-independent quantum key distribution from generalized CHSH inequalities*, Quantum 5, 444 (2021) [ABSTRACT]; **L. Wooltorton, P. Brown, R. Colbeck**, *Device-Independent Quantum Key Distribution with Arbitrarily Small Nonlocality*, Phys. Rev. Lett. 132, 210802 (2024), arXiv:2309.09650 [ABSTRACT + SNIPPETS].
  Asymmetric CHSH inequalities $\beta(E_{00} + E_{01}) + E_{10} - E_{11} \le 2\sqrt{1 + \beta^2}$ and tangent hyperplanes to the TLM boundary self-testing the singlet arbitrarily close to the local boundary.

## 2. Exclusivity graphs and Lovász theta body
- **A. Cabello, S. Severini, A. Winter**, *Graph-Theoretic Approach to Quantum Correlations*, Phys. Rev. Lett. 112, 040401 (2014), arXiv:1401.7081 (and earlier arXiv:1010.2163) [ABSTRACT + SNIPPETS].
  Establishes that classical, quantum, and no-signaling optima of exclusivity-graph correlation sums equal $\alpha(G)$, $\vartheta(G)$, and $\alpha^*(G)$ respectively. For CHSH, the 8-event exclusivity graph is isomorphic to the circulant / Möbius ladder $Ci_8[1,4]$ with $\alpha(Ci_8[1,4]) = 3$ and $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$.
- **S. Abramsky, A. Brandenburger**, *The sheaf-theoretic structure of non-locality and contextuality*, New J. Phys. 13, 113036 (2011) [CITED, NOT RE-READ HERE].

## 3. Born geometry and T-duality
- **L. Freidel, R. G. Leigh, D. Minic**, *Born Reciprocity in String Theory and the Nature of Spacetime*, Phys. Lett. B 730, 302 (2014), arXiv:1307.7080 [ABSTRACT + SNIPPETS]; *Quantum Gravity, Dynamical Phase Space and String Theory*, arXiv:1405.3949 (2014) [ABSTRACT].
  Introduces Born geometry $(\omega, \eta, H)$ and the anti-commuting para-quaternionic triple $(I, J, K)$ unifying complex, real/para-complex, and symplectic structures on a doubled space. Does not formalize discrete Bell/CHSH bounds or exclusivity graphs.
- **Born Geometry via Künneth Structures and Recursion Operators**, Commun. Math. Phys. (2025), arXiv:2410.15402 [ABSTRACT + SNIPPETS]; **Integrable Born structures on 6D nilpotent Lie algebras**, arXiv:2411.04856 (2025) [SNIPPETS]; **Born Geometry, Metaparticles, and an Effective Geometric...**, arXiv:2608.26413 (2026) [SNIPPETS].
  Recent mathematical and physical developments in Born geometry (bi-Lagrangian / pseudo-Kähler / Künneth intersection, modular phase-space regularization). Still no Lean 4 formalization connecting Born $(I, J, K)$ to Bell/TLM correlation boundaries.

## 4. Frustrated XY rings and Josephson $\pi$-junction loops (Prediction P5 — Null Hypothesis Confirmed)
- **L. N. Bulaevskii, V. V. Kuzii, A. A. Sobyanin**, *Superconducting system with weak coupling to the current in the ground state*, JETP Lett. 25, 290 (1977) [CITED VIA SNIPPET in cond-mat/0312165]; **A. Bauer et al.**, *Spontaneous supercurrent induced by ferromagnetic $\pi$-junctions*, arXiv:cond-mat/0312165 (2003) [SNIPPETS].
- **T. P. Orlando et al.**, *Superconducting persistent-current qubit*, Phys. Rev. B 60, 15398 (1999) / **J. E. Mooij et al.**, Science 285, 1036 (1999) [STANDARD REFERENCE, NOT RE-READ IN FULL HERE].
- **Recent frustrated Josephson / XY literature**: **V. V. Ryazanov et al.**, *PRL* 86, 2427 (2001) & **A. K. Feofanov et al.**, *Implementation of superconductor/ferromagnet/superconductor $\pi$-shifters in superconducting digital and quantum circuits*, *Nature Physics* 6, 593 (2010) [SNIPPETS]; *Magnetization Dynamics in Proximity-Coupled SFS Structures*, *Phys. Rev. Applied* 19, 034025 (2023) [ABSTRACT + SNIPPETS]; **G. R. Frazier, C. Lelievre, Y. Li**, *Tunable Nonintegral Flux Trapping in Josephson Networks* (2026) [SUMMARY].

**Verdict on P5 (null hypothesis of novelty)**:
**CONFIRMED.** The $U(1)$ frustrated ring functional $S_w(\Phi) = \sum_{j=1}^{m-1} w_j \cos(\theta_j) + w_m \cos(\Phi - \sum \theta_j)$ is isomorphic to the Josephson free energy of an $m$-junction superconducting loop pierced by magnetic flux $\Phi$ (with Josephson inductances $L_j \propto 1/w_j$). In that literature, the $\Phi = \pi$ pitchfork bifurcation for spontaneous loop currents (non-collinear ground state) is the standard critical inductance criterion $\sum_{j \neq m} L_j > L_m$, i.e. $\sum_{j \neq m} 1/w_j > 1/w_m$ (giving $\alpha_c = 1/2$ for the 3-junction flux qubit and $\alpha_c = 1/(m-1)$ in general, hence $1/3$ for $m = 4$). For $\Phi \in (0, \pi)$, $\sin \Phi \neq 0$ drives a nonzero circulating current for any positive couplings.

## 5. Experimental loophole-free Bell tests & finite-temperature thermal nonlocality (`AGENTS.md` Rule 5)
- **S. Storz et al. (Wallraff group, ETH Zurich)**, *Loophole-free Bell inequality violation with superconducting circuits*, *Nature* 617, 265–270 (2023) [ABSTRACT + SNIPPETS].
  30 m cryogenic microwave link, >1M experimental trials, average CHSH value $S = 2.0747 \pm 0.0033$ (>22$\sigma$ violation, readout fidelity > 98%). Demonstrates loophole-free Bell nonlocality directly on superconducting circuits — the same physical platform as Josephson flux rings.
- **B. Hensen et al.**, *Loophole-free Bell inequality violation using electron spins separated by 1.3 kilometres*, *Nature* 526, 682–686 (2015); **M. Giustina et al.**, *Phys. Rev. Lett.* 115, 250401 (2015); **L. K. Shalm et al.**, *Phys. Rev. Lett.* 115, 250402 (2015) [CITED VIA SNIPPETS].
- **M. C. Arnesen, S. Bose, V. Vedral**, *Natural Thermal and Magnetic Entanglement in the 1D Heisenberg Model*, *Phys. Rev. Lett.* 87, 017901 (2001) [CITED VIA SNIPPET]; **X. Wang**, *Threshold temperature for pairwise and many-particle thermal entanglement in the isotropic Heisenberg model*, arXiv:quant-ph/0202108 (2002) [ABSTRACT + SNIPPETS]; *Asymmetric steerability of quantum equilibrium and nonequilibrium steady states*, *Phys. Rev. A* 104, 042404 (2021) [ABSTRACT]; *Quantum correlations and coherence in a two-qubit anisotropic XY model*, arXiv:2606.07051 (2026) [SNIPPETS].
  Establishes the exact finite-temperature two-qubit antiferromagnetic Heisenberg thermal state (Werner state with visibility $V(T) = (1 - e^{-4J/k_B T})/(1 + 3 e^{-4J/k_B T})$), its entanglement threshold $T_{\text{ent}} = 4J/(k_B \ln 3)$, and the strict finite-$T$ hierarchy $T_{\text{Bell}} < T_{\text{ent}}$.

## 6. Honest scope of originality
No novelty is claimed for:
- Unweighted CHSH and Tsirelson's bound $2\sqrt{2}$ (already in Mathlib `CHSH.lean`).
- The 4-cycle weighted threshold $1/w \ge 1/u + 1/v + 1/t$ (Lawson–Linden–Popescu 2010) or the $U(1)$ ring frustration threshold at $\Phi = \pi$ (Josephson $\pi$-ring / flux-qubit inductance criterion).
- The real Tsirelson–Landau–Masanes (TLM) `(2,2,2)` boundary (Tsirelson 1987, Landau 1988, Masanes 2003), the asymmetric CHSH Tsirelson bound $2\sqrt{1 + \beta^2}$ (Woodhead–Acín–Pironio 2021), the para-quaternionic Born triple $(I, J, K)$ itself (Freidel–Leigh–Minic 2014), or the two-qubit thermal Heisenberg entanglement threshold (Arnesen–Bose–Vedral 2001).

What is specific to `experiments/EPR_born_chsh` is:
1. A self-contained 15-module Lean 4 + Mathlib formalization unifying Born geometry $(I, J, K; \eta, \omega, H)$, the exact `↔` series-resistance threshold for ALL $N \ge 1$ (`born_general_cycle_series_resistance_iff`), CSW Lovász $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$, TLM, asymmetric CHSH $2\sqrt{1+\beta^2}$, self-testing rigidity, and finite-$T$ thermal Werner complementarity (`BornQuantumPhysics.lean`).
2. The quantitative symplectic-floor elevation bounds (`8/3 - \delta^4/6`, `24/5 - \delta^4/10`), the **Born–Hermitian / Symplectic TLM boundary** (`born_TLM_hermitian_bound`), and the **Universal Born–Symplectic Complementarity Lifting Theorem** (`born_universal_symplectic_lift`) with exact $SO(2)$ orbit and Bell–Symplectic monogamy for arbitrary $(m, n)$ bipartite Bell matrices, operationalized directly as anticommuting Pauli measurement quadratures $\{A_i, A_i^\perp\} = 0$ and Josephson energy–supercurrent quadratures.


