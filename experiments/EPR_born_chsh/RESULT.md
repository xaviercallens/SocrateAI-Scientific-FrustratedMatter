# RESULT — Géométrie de Born, frustration CHSH pondérée et pont CSW en Lean 4 (28 déc. 2026)

- **Piste** : `experiments/EPR_born_chsh/` (autonome ; ne dépend pas des théorèmes T1–T9 de `FOUNDATIONS.md`).
- **Préréglages** :
  - `prereg/EPR_CYCLE.md` (Claude / Fable 5.2, 27 déc. 2026, SHA-256 `ba499a84886a0bdc7cdfe0175e0eddaf9cc1a6758f636d3d84e7da59c315b8d5`).
  - `prereg/EPR_BORN_OMEGA.md` (bloc figé du 27 déc. 2026 + amendement Tier B daté du 28 déc. 2026 avant formalisation des Parties 7–8).
- **Revue de littérature (`AGENTS.md` règle 7)** : `docs/LITERATURE_2026-12-28_born_chsh_epr.md` et entrée ajoutée à `docs/LITERATURE.md`.
- **Statut épistémologique (`AGENTS.md` règles 2 & 4, `H-TIER`)** :
  - `lean/FrustratedCycle.lean` et `lean/FrustratedCycleReal.lean` : produits par **Claude (Fable 5.2)**, vérifiés indépendamment par **`agy` (Gemini)** dans `VERIFY_FrustratedCycle.md` (`accept_with_notes`). Aucun tier n'est auto-promu ; la promotion finale au tier `[A]` appartient au propriétaire.
  - `lean/BornCHSH.lean` (Parties 1–8) : compilé et étendu par **`agy` (Gemini)** — **proposed tier A (awaiting independent cross-model verifier — Claude Code / Hermes — and `VERIFY.md`)**.
  - Falsification P1 ($\Phi \in (0, \pi)$) et effondrement dimensionnel P2 ($S_w^B = S_w^{U1}$) : preuves papier **`[C]`** (non mécanisées en Lean 4).

## 1. Artefacts Lean 4 compilés (Lean `4.26.0` + Mathlib `v4.26.0`)

| Fichier | SHA-256 | Build noyau | Contrôle statique (`sorry`/`admit`/`native_decide`/`axiom`) | Axiomes (`#print axioms`) | Mutants tués |
|---|---|---|---|---|---|
| `lean/FrustratedCycle.lean` (verbatim, 9 thms, sans Mathlib) | `9089da3bd401c17281ed8b9828709b0a83d64251c707ee07a65022c2c19b472c` | `EXIT=0` | `0 / 0 / 0 / 0` | `frustrated`: aucun ; `signs_*`, `chsh_le_two`: `[propext, Quot.sound]` ; `three_step_*`, `one_third*`: `[propext, Classical.choice, Quot.sound]` | **5/5** (indépendant) |
| `lean/FrustratedCycleReal.lean` (4 thms, 1 ligne `open scoped InnerProductSpace`) | `9fc5aab72d3be1daf6929f0b07186dc9f430eff2ac15b6ded494956b35bfeb3e` | `EXIT=0` | `0 / 0 / 0 / 0` | Tous les 4 (`three_step_real`, `inner_eq_one_sub_half_dist_sq`, `vectors_le_signs`, `one_third_real`): `[propext, Classical.choice, Quot.sound]` | **5/5** (indépendant) |
| `lean/BornCHSH.lean` (Parties 1–8, 44 théorèmes) | `9823ec8867ae59e960344120673abd06eb42a4b1619aa239e5817d5b4e2dda55` | `EXIT=0` (`lake build BornCHSH`, 0 warning, 0 error) | `0 / 0 / 0 / 0` | `chsh_classical_bound`: aucun ; `chsh_graph_frustration`: `[propext, Quot.sound]` ; tous les autres théorèmes sur `ℝ`: `[propext, Classical.choice, Quot.sound]` | **8/8** (auto-audit, vérification indépendante demandée) |

## 2. Synthèse des résultats formalisés dans `lean/BornCHSH.lean` (Parties 1–8)
1. **Parties 1–4** : algèbre de Born $(\eta, \omega, H, J)$ sur $V = \mathbb{R}^2 \times \mathbb{R}^2$, frustration combinatoire $\alpha(Ci_8[1,4]) \le 3$ (`chsh_graph_frustration`, sans `Classical.choice` ni `native_decide`), borne classique $|S| \le 2$ (`chsh_classical_bound`, sans axiome), atteinte exacte $2\sqrt{2} > 2$ (`bornCHSH_eq_tsirelson`, `born_violates_bell`) et borne supérieure $|S| \le 2\sqrt{2}$ (`born_tsirelson_bound`).
2. **Partie 5** : Cauchy-Schwarz hermitienne (`H_omega_cauchy_schwarz_sq`, identité de Lagrange complexe), borne couplée de Born (`eta_omega_bound`), écart quadratique des trois pas (`born_weighted_one_third_gap`) et relèvement strict du seuil P3 (`born_symplectic_floor_raises_threshold` : $S_{(1,1,1,1/3)} \le 8/3 - \delta^4/6$, capturant l'exposant exact $\delta^4$ dû à l'annulation des termes $\delta^2$ au seuil $1/3$).
3. **Partie 6** : témoin rationnel pythagoricien explicite de non-vacuité pour P3 (`born_symplectic_floor_non_vacuous`, $\delta = 3/5$).
4. **Partie 7** : caractérisation exacte (`↔`) du critère des résistances en série en $\Phi = \pi$ sur `BornVec` (`born_weighted_le_signs`, `born_series_resistance_necessary`, `born_series_resistance_iff`) — la nécessité est prouvée de façon purement algébrique par projection stéréographique rationnelle (`stereoP`/`stereoD`), sans trigonométrie ni racine carrée.
5. **Partie 8** : pont CSW complet pour $Ci_8[1,4]$ dans `BornVec` :
   - Borne supérieure universelle de Lovász `lovasz_theta_ci8_le` ($\sum_{i=0}^7 H(c, v_i)^2 \le 2 + \sqrt{2}$ pour toute représentation orthonormale `v : Fin 8 → BornVec` et toute poignée unitaire `c`), certifiée par une identité SOS exacte à 4 carrés (`lovasz_ci8_scalar_sos`, `lovasz_ci8_quad_bound`).
   - Représentation orthonormale explicite (`ci8Vec`, `ci8Handle`, `ci8Vec_unit`, `ci8Vec_orth`, `ci8Handle_unit`) atteignant exactement `lovasz_theta_ci8_attained` ($= 2 + \sqrt{2}$).

## 3. Résultats de la revue bibliographique P5 (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`)
- **P5 confirmée** : aucune nouveauté n'est revendiquée pour CHSH non pondéré (déjà dans Mathlib `CHSH.lean`), ni pour le critère du 4-cycle pondéré en $\Phi = \pi$ (Lawson, Linden & Popescu, arXiv:1011.6245), ni pour la bifurcation $U(1)$ des anneaux frustrés en $\Phi = \pi$ (critère d'inductance critique $\sum_{j \neq m} L_j > L_m$ des boucles à jonctions Josephson avec jonction-$\pi$, Bulaevskii–Kuzii–Sobyanin 1977, Mooij–Orlando 1999).
- **Portée interprétative explicite** : `BornCHSH.lean` certifie l'algèbre des formes bilinéaires $(\eta, \omega, H)$ sur $\mathbb{R}^2 \times \mathbb{R}^2 \cong \mathbb{C}^2$ et le graphe $Ci_8[1,4]$ ; il ne dérive pas la règle de Born ni la structure probabiliste complète d'un espace-temps T-dual.

## 4. Mini-checker Rust Arb 256 bits (`arb_checker/`, **proposed tier B — awaiting independent verifier**)
- **Architecture** : reprend `ball.rs` (`flint3-sys = "=3.6.1"`, FLINT/Arb 256 bits) de `SocrateAI-Numerica/phase3/c1_checker`, étendu de wrappers sûrs (`Ball::pi`, `Ball::cos`, `Ball::interval`). SHA-256 : `src/ball.rs` (`cd32c2087dc4aec8587f5b96ab9e1b87b7061e302db2d0a687cf76ba020454f2`), `src/main.rs` (`750c412f23c5a9e9d95c43c1379f8d3505c1e1c770c74b990154a48f3658378c`).
- **Exécution** (`cargo test --release` : **5/5 passés en 0,01 s** ; `cargo run --release` : `ALL_ARB_TIER_B_CHECKS_PASSED`) :
  - **C1** : Tsirelson $= [2.828427124746190097603377 \pm 4.49\times 10^{-25}]$ ; Lovász $\vartheta(Ci_8[1,4]) = [3.414213562373095048801689 \pm 2.76\times 10^{-25}]$.
  - **C2 (P3)** : séparation stricte $S_{\text{opt}}(1/3, \delta) < 8/3 - \delta^4/6$ certifiée en boules Arb pour $\delta \in \{1/5, 2/5, 3/5, 4/5, 1\}$ et inclusion exacte de $8/3$ à $\delta = 0$.
  - **C2-GLOBAL** : recouvrement rigoureux par $32 \times 32 = 1\,024$ boîtes Arb 2D sur tout $[-4/5, 4/5]^2$ à $\delta = 3/5$ : $\sup \le [2.614615418668836 \pm 3.56\times 10^{-16}] < B_{\text{Lean}} = [2.645066666666667 \pm 3.34\times 10^{-16}]$.
  - **C3 (P1)** : avantage strict certifié à $w = 1/20, \Phi = \pi/2, \theta = -3/100$ : $f = [3.002521008957830 \pm 4.68\times 10^{-16}] > S^C = 3$ (`adv_lo >= 0.002521008957`).
  - **C4 (N3 + mutant fail-closed)** : inclusion de $4/3$ à $\delta = 1$ ; le mutant de borne fausse $8/3 - \delta^2$ à $\delta = 1/5$ est rejeté (`2.6266666666667 < S_opt = 2.6651254771771`).
- **Frontière de confiance** : suppose la correction du compilateur Rust et de la bibliothèque C FLINT/Arb 3.6.1 ; **proposed tier B** uniquement tant qu'un vérificateur indépendant n'a pas rejoué `cargo test --release`.

## 5. Audit du pont `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH.lean`
- Enregistré dans `AUDIT_DOUBLEFIELDTHEORY_BRIDGE.md` (SHA-256 `3dc674926f9a488e165ce36f81d0d586ebe38ed610af7352ac5cc10ac24553a8`) et planifié dans `IMPLEMENTATION_PLAN.md` et `ROADMAP.md`.
- **13 fichiers, 173 théorèmes, 0 `sorry`** (audit statique après retrait des commentaires) ; compilation verbatim vérifiée en Lean `4.26.0` pour `OddMetricInvariance.lean` (`[propext, Quot.sound]`, sans `Classical.choice`) et `RationalTDuality.lean`.
- Plongement canonique `embed : GenVec2 → BornVec` préservant $\eta$ et identifiant `factorizedT1 ∘ factorizedT2` à `BornCHSH.J` ; le cisaillement de champ $B$ `bShear b` de $O(2,2;\mathbb{Z})$ préserve $\eta$ tout en injectant un décalage symplectique $2b(x_1 y_2 - x_2 y_1)$ sur $\omega$, reliant directement le $B$-field au plancher $\delta > 0$ de P3.

## 6. Limites et demande de vérification indépendante
- `BornCHSH.lean` (Parties 1–8) et `arb_checker/` ont uniquement subi l'auto-audit du producteur (`agy` / Gemini) : **une vérification indépendante par une autre famille de modèles (Claude Code / Hermes via AMCP + PR) est requise avant toute promotion aux tiers `[A]` / `[B]`**.
- Les preuves P1 (absence de seuil pour $\Phi \in (0, \pi)$) et P2 (effondrement dimensionnel $S_w^B = S_w^{U1}$) restent au tier `[C]` (preuves analytiques non mécanisées, avec témoin numérique certifié `[B]` pour P1 à $w = 1/20, \Phi = \pi/2$).

