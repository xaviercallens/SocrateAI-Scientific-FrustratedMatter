# Preregistration P12 — Born-Symplectic Tilted CHSH (Non-Zero Marginals) & Partial-Entanglement Self-Testing

- **Track**: `experiments/EPR_born_chsh` (`SocrateAI-Scientific-FrustratedMatter`)
- **Date (frozen prior to implementation)**: 2026-12-29
- **Prior art reviewed first (`AGENTS.md` Rule 7)**:
  - A. Acín, S. Massar, S. Pironio, *PRL* 108, 100402 (2012) — tilted CHSH $I_\alpha = \alpha\langle A_0\rangle + \langle A_0 B_0\rangle + \langle A_0 B_1\rangle + \langle A_1 B_0\rangle - \langle A_1 B_1\rangle \le \sqrt{8 + 2\alpha^2}$ vs classical $2 + |\alpha|$.
  - T. H. Yang, M. Navascués, *PRA* 87, 050102(R) (2013); C. Bamps, S. Pironio, *PRA* 91, 052111 (2015) — SOS self-testing of all partially entangled two-qubit states $|\psi_\theta\rangle = \cos\theta|00\rangle + \sin\theta|11\rangle$ ($\cos^2(2\theta) = 2\alpha^2/(4+\alpha^2)$).
  - E. S. Gómez et al., *PRA* 99, 032108 (2019) — experimental SPDC ($V \approx 0.997$) partial-entanglement tilted-CHSH self-testing showing sharp noise sensitivity near $\alpha \to 2$.
  - A. Mehta, C. Paddock, L. Wooltorton, *TQC 2025*, `arXiv:2406.04986` — compiled tilted-CHSH self-testing.
  - T. Zhao, N. Yu, `arXiv:2604.03884` (Apr 2026) — Lean 4 formalization of standard (unweighted, zero-marginal) CHSH rigidity.
- **No novelty claimed for**: tilted CHSH bound $\sqrt{8 + 2\alpha^2}$, classical bound $2 + |\alpha|$, or standard partial-entanglement self-testing.
- **Specific contributions tested here**:
  1. Lean 4.26.0 + Mathlib formalization (`BornTiltedCHSH.lean`, 16th module, 0 `sorry`) of tilted CHSH with non-zero marginals in discrete Born geometry.
  2. **Tilted Born–Symplectic Complementarity Circle** $I_{\alpha,\eta}^2 + I_{\alpha,\omega}^2 \le 8 + 2\alpha^2$ and **unconditional Tilted Bell–Symplectic Monogamy** ($|I_{\alpha,\omega}| > 2 + |\alpha| \implies |I_{\alpha,\eta}| < 2 + |\alpha|$ for ALL $\alpha \in \mathbb{R}$).
  3. Zero-square-root exact self-testing rigidity inside `BornVec`: $I_{\alpha,\eta}^2 = 8 + 2\alpha^2 \implies I_{\alpha,\omega} = 0$, $H(v_0, v_1) = -\alpha^2/4$, $H(u_0, u_1) = 0$, and $H(u_0, e_0)^2 = \frac{2\alpha^2}{4+\alpha^2} = \cos^2(2\theta)$.

## Hypotheses & Kill Criteria

| ID | Hypothesis | Exact Mathematical / Numerical Target | Kill Criterion |
|---|---|---|---|
| **P12.1** | Classical & Born tilted CHSH bounds + strict gap on $|\alpha| < 2$ | Classical $|I_\alpha^{\text{cl}}| \le 2 + |\alpha|$; Born $I_{\alpha,\eta}^2 \le 8 + 2\alpha^2$ under $H(e_0, Jv_j) = 0$; gap $(8+2\alpha^2) - (2+|\alpha|)^2 = (2-|\alpha|)^2 > 0$ for $|\alpha| < 2$ | Any `sorry`, non-standard axiom, or counterexample |
| **P12.2** | Tilted Born–Symplectic Complementarity Circle & Monogamy | $I_{\alpha,\eta}^2 + I_{\alpha,\omega}^2 \le 8 + 2\alpha^2$ and $|I_{\alpha,\omega}| > 2+|\alpha| \implies |I_{\alpha,\eta}| < 2+|\alpha|$ for all $\alpha \in \mathbb{R}$ | Violation of circle or monogamy in Lean or random stress test |
| **P12.3** | Exact attainment & full $SO(2)$ orbit in `BornVec` for all $|\alpha| \le 2$ | Explicit `BornVec` witness attains $I_{\alpha,\eta} = \sqrt{8+2\alpha^2}$, $I_{\alpha,\omega} = 0$; `rotCS c s` traces $(c\sqrt{8+2\alpha^2}, -s\sqrt{8+2\alpha^2})$ | Witness fails unit norm, orthogonality, or attainment |
| **P12.4** | Exact partial-entanglement self-testing rigidity | $I_{\alpha,\eta}^2 = 8+2\alpha^2 \implies I_{\alpha,\omega}=0 \land H(v_0,v_1)=-\alpha^2/4 \land H(u_0,u_1)=0 \land (4+\alpha^2)H(u_0,e_0)^2 = 2\alpha^2$ | Any rigidity implication fails or requires unverified axioms |
| **P12.5** | Exact `4x4` quantum $|\psi_\theta\rangle$ realization + negative controls | Stdlib `4x4` Pauli trace matches $\sqrt{8+2\alpha^2}$ to $< 10^{-12}$, $I_{\alpha,\omega}=0$, circle $= 8+2\alpha^2$; negative controls at $\alpha = 2$ (product state, $0$ advantage) and $V = 0.997$ SPDC noise cutoff | Residual $> 10^{-10}$ or failed pytest |

## Fail-Closed Mutation Audit (5 mutants, all must be rejected by Lean 4)
- **T1**: False tighter bound $I_{\alpha,\eta}^2 \le 8 + \alpha^2$ (missing factor 2 on $\alpha^2$).
- **T2**: Drop $H(e_0, Jv_0) = 0$ orthogonality assumption.
- **T3**: False Bob overlap $H(v_0, v_1) = +\alpha^2/4$ (wrong sign).
- **T4**: False marginal Schmidt identity $(4+\alpha^2)H(u_0,e_0)^2 = \alpha^2$ (missing factor 2).
- **T5**: False strict classical violation at $|\alpha| = 2$.

## Epistemological Governance
- `BornTiltedCHSH.lean` carries **proposed Tier `[A]`** pending independent cross-family V2 replay (`Producer != Verifier`, `H-TIER`).
- Python `4x4` Pauli script carries **Tier `[X]`**. No tier is promoted by the producer.
