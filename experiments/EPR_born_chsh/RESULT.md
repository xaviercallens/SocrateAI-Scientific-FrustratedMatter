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

## 5. Pont formel Lean 4 `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH.lean` (Phase 3, **proposed tier A**)
- Préréglage figé : `prereg/P_BORN_DFT_BRIDGE.md` (SHA-256 `893da7ba624c2b5a53cfc516f1845d301a46e4f72cab82f357f53ae269d16d53`) ; audit : `AUDIT_DOUBLEFIELDTHEORY_BRIDGE.md` (`3dc67492…`).
- Modules compilés sous Lean `4.26.0` + Mathlib `v4.26.0` (`lake build OddMetricInvariance BornDFTBridge` : **0 erreur, 0 warning**) :
  - `lean/OddMetricInvariance.lean` (verbatim `Agora-LeanMaster`, SHA-256 `cb8f9417db7544a64dbdac1d5ecd1bf34eabc78626c6b64097d0fe18eac32d0c`, 9 thms) : validé également par ASH `agora-ctl lean-verify` (`status: pass`, axiomes `[propext, Quot.sound]`).
  - `lean/BornDFTBridge.lean` (SHA-256 `2484d9b852c810b4e8ee15b0ad5defaf4412dc46ff298d2aff5ee3e256b8d708`, **15 théorèmes**, `0 sorry`, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués**) : certifie `embed_eta`, `embed_T1_T2_eq_J`, l'invariance compacte de `bornCHSHOf` sous `T1`/`T2`/`J`, la loi exacte `omega_bShear_shift`, les contrôles négatifs (`omega_bShear_zero_eq`, `symmetric_bShift_breaks_born_eta`) et le témoin entier rationnel `bShear_activates_symplectic_floor_P3` (`b = 0 ⇒ ω = 0`, `b = 1 ⇒ δ = 2/3 > 0 ⇒ S_(1,1,1,1/3) ≤ 8/3 - (2/3)^4/6 < 8/3`).

## 6. Mécanisation Lean 4 de P1 et P2 pour `Φ ∈ (0, π)` (Phase 4, **proposed tier A**)
- Préréglage figé : `prereg/P_BORN_PHI_P1_P2.md` (SHA-256 `7686c0c5c6dffc8b7188cb5a7d7c27adff536654f3f2e2299184c0327dc09d89`).
- `lean/BornCHSH_Phi.lean` (SHA-256 `20da8650868d2d52f0e8246027d862b4a19347717a07ee38f49dc5991c78e805`, **17 théorèmes**, `0 sorry`, `lake build BornCHSH_Phi` : **0 erreur, 0 warning**, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués**) :
  - **P1 (`born_phi_strict_advantage_open_interval`)** : pour tout `Φ ∈ (0, π)` et tous poids `w1, w2, w3, w4 > 0`, un quadruple `H`-unitaire du secteur `U(1)` bat strictement toutes les 16 assignations de signes classiques `±1` (le seuil `1/3` est strictement singulier en `Φ = π`).
  - **P2 (`born_phi_dimensional_collapse`)** : pour tout `Φ` avec `0 ≤ sin Φ` et tout quadruple `H`-unitaire 4D `BornVec`, il existe un quadruple `H`-unitaire `U(1)` de valeur supérieure ou égale (`S_w^B(Φ) = S_w^{U1}(Φ)`).
  - **Témoins négatifs N1–N3** : `born_phi_zero_le_sum` (`Φ = 0`), `born_phi_pi_eq_bornWeighted` (`Φ = π`), `born_phi_tree_w4_zero` (`w4 = 0`).

## 7. Porte d'hygiène corpus Lean 4 & boucle AgoraSwarmHermes (Phases 5–6)
- `tools/lean_corpus_gate.py` (Python 3 stdlib, retrait des commentaires imbriqués `/- ... -/` et `-- ...`, `--self-test` : **5/5 PASS**) :
  - Scan strict sur `experiments/EPR_born_chsh/lean/` : **7 fichiers propres, 114 théorèmes, `0 sorry` / `0 admit` / `0 native_decide` / `0 axiom`**.
  - Scan multi-dépôts (`FrustratedMatter` + `SocrateAI-Numerica` + `Agora-LeanMaster/DoubleFieldTheory`) : **198+ fichiers propres, `0` quarantaine** (manifeste prêt pour RAG CPU / `Goal G3` sur `socreateai-agora-hermes-node1`).
- `tools/ash_goal_loop.py` (SHA-256 `26f86304…`, `--self-test` : **PASS**) : pilote de boucle autonome intégrant AMCP inbox filtré par dépôt, `lean_corpus_gate --strict`, `arb_checker` (6/6), et `agora-ctl route` (`receipt_sha256: 97b6714ce7e71ed80b21460cad8ac71cafb068fc923e63659b8e41570c937f73`, `local_oracles_ok: true`, `next_action: AWAITING_CROSS_MODEL_V2_VERDICT`).
- Contrôles ASH (`AgoraSwarmHermes`) : Elenchus gate (`penalty_energy: 0.0`), `lean-verify` (`OddMetricInvariance.lean` PASS), EGM dry-run (`status: pass`, `drift_clean: true`), contrats PR `agora_task` validés (`agora_pr_loop.py check` + `agora-ctl loop plan` : `accepted: true`).

## 8. Cycles généraux à $2n$ arêtes P4, 6-cycle $3\sqrt{3}$, équivalence exacte `↔` et extension Arb C5 (Phases 6–7, **proposed tier A / B**)
- Préréglages figés : `prereg/P_BORN_2N_CYCLES_P4.md` (`9d8f9889…`) et `prereg/P_BORN_GENERAL_IFF_REPRO.md` (SHA-256 `ca03c0fa115a2e16f892babf183e70b0dc8e16db9fd0c422c644966196e7c82c`).
- `lean/BornCyclesP4.lean` (SHA-256 `aed412f44352585314a43adbe8c82ae39da532ed638cc60b8d1e89c785663d83`, **23 théorèmes**, `0 sorry`, `lake build BornCyclesP4` : **0 erreur, 0 warning**, axiomes `[propext, Classical.choice, Quot.sound]`, **8/8 mutants tués** = 5 Phase 6 + 3 Phase 7) :
  - **Équivalence exacte `↔` en $\Phi = \pi$ pour TOUT $N \ge 1$ (`born_general_cycle_series_resistance_le`, `born_general_cycle_series_resistance_necessary`, `born_general_cycle_series_resistance_iff`)** : un avantage vectoriel existe dans `BornVec` ssi $1 < w_{\text{last}} \sum_{i=0}^{N-1} w_i^{-1}$ (nécessité prouvée sans racine carrée ni trigonométrie via `stereoVec` et sommes partielles `prefixR`, unifiant CHSH `N = 3`, Braunstein–Caves `N = 5` et tous les `(N + 1)`-cycles).
  - **6-cycle Braunstein–Caves ($n = 3$)** : borne supérieure `born_six_cycle_le_three_sqrt_three` ($S_6 \le 3\sqrt{3}$, certificat SOS exact à 4 carrés), atteinte exacte `born_six_cycle_attained` ($= 3\sqrt{3}$) et violation stricte de la borne classique `4` (`born_six_cycle_violates_classical`).
  - **Seuil exact $w = 1/5$ et plancher symplectique P3 sur le 6-cycle** : `born_six_cycle_symplectic_floor_raises_threshold` ($S_{(1,1,1,1,1,1/5)} \le 24/5 - \delta^4/10 < 24/5$) + témoin rationnel explicite de non-vacuité (`born_six_cycle_symplectic_floor_non_vacuous`, $\delta = 3/5$).
  - **Révision P4 générale en $\Phi \in (0, \pi)$ (`born_general_cycle_phi_beats_all_signs`)** : pour tout $N \ge 1$, $w_{\text{last}} > 0$ et $\Phi \in (0, \pi)$, le secteur `U(1)` bat strictement toutes les $2^{N+1}$ assignations classiques $\pm 1$.
- **Paquet Lake autonome & rejeu V2 en une commande** : `lean/lean-toolchain` (`v4.26.0`), `lean/lakefile.toml` (SHA-256 `a82d7def…`, 7 modules, **122 théorèmes propres, 0 quarantaine**), `lean/.gitignore`, et `tools/verify_all.sh` (SHA-256 `6017b1fe…`, exécution bout-en-bout `ALL_INDEPENDENT_V2_REPLAY_CHECKS_PASSED`).
- **Extension Arb 256 bits C5** (`arb_checker/src/main.rs`, SHA-256 `43a9a79a…`, `cargo test --release` : **6/6 passés en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`) :
  - `C5 6-cycle BC = [5.196152422706631880582339 +/- 2.46e-26]` ($4 < 3\sqrt{3} < 6$).
  - `C5 6-cycle P3 (delta=1/5)` : témoin exact `[4.7755917942265 +/- 4.25e-14] < B_Lean = [4.7998400000000 +/- 3e-18]` ; mutant `24/5 - d^2 = [4.7600000000000 +/- 3e-18]` **tué**.

## 9. Phase 8 : Triple para-quaternionique de Born `(I, J, K)`, frontière TLM symplectique & CHSH asymétrique (`BornTLM.lean` + Arb C6, **proposed tier A / B**)
- Préréglage figé : `prereg/P_BORN_TLM_ASYMMETRIC.md` (SHA-256 `b0ad4407b11c1a76c8f574bb884e7c6b4760fac925c0fa1124d74cae2d66a181`), adossé à la revue de littérature enrichie (`docs/LITERATURE_2026-12-28_born_chsh_epr.md` : Tsirelson 1987, Landau 1988, Masanes 2003, Woodhead–Acín–Pironio *Quantum* 5, 443 (2021), Wooltorton–Brown–Colbeck PRL 132, 210802 (2024), PRA 109, 022408 (2024), Freidel–Leigh–Minic 2014–2026).
- `lean/BornTLM.lean` (312 lignes, **22 théorèmes**, `0 sorry`, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués**) :
  - **Triple para-quaternionique de Born (`I_born`, `J`, `K_born`)** : `I_born_sq` (`I² = -1`), `K_born_sq` (`K² = +1`), anti-commutation par paires (`I_J_anticomm`, `K_J_anticomm`, `K_I_anticomm`), `H_I_born_eq_omega` (`H(I u, w) = ω(u, w)`), `H_self_I_born`, `I_born_isometry`.
  - **Frontière TLM réelle (`born_TLM_real_bound`)** : pour tous vecteurs `H`-unitaires, `|c00·c01 - c10·c11| ≤ √((1 - c00²)(1 - c01²)) + √((1 - c10²)(1 - c11²))` (pas de nouveauté revendiquée ; art antérieur Tsirelson–Landau–Masanes).
  - **Frontière TLM hermitienne / symplectique (`born_TLM_hermitian_bound`)** : projection orthogonale sur la droite complexe `span{u_i, I_born u_i}` donnant `|(c00·c01 + ω00·ω01) - (c10·c11 + ω10·ω11)| ≤ √((1 - c00² - ω00²)(1 - c01² - ω01²)) + √((1 - c10² - ω10²)(1 - c11² - ω11²))`, réduction exacte à TLM sur coupe lagrangienne (`born_TLM_hermitian_lagrangian_slice`, `ω = 0`), et témoin rationnel de non-vacuité à contraction stricte (`born_TLM_hermitian_non_vacuous`, `0 < 9/25`).
  - **CHSH asymétrique (`Woodhead–Acín–Pironio 2021`)** : borne exacte `born_asymmetric_chsh_tsirelson_bound` (`|S_β| ≤ 2√(1 + β²)` pour tout `β ∈ ℝ`), atteinte exacte `born_asymmetric_chsh_attained`, borne classique `born_asymmetric_chsh_classical_bound` (`≤ 2 max(β, 1)`), et violation stricte pour tout `β > 0` (`born_asymmetric_chsh_violates_classical`).
- **Extension Arb 256 bits C6** (`arb_checker/src/main.rs`, 329 lignes, `cargo test --release` : **7/7 passés en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`) : certifie `2 max(β, 1) < 2√(1 + β²)` pour `β ∈ {1/5, 1/2, 1, 2, 5}` et la contraction symplectique TLM `0 < 9/25`.
- **Modularisation conforme au coach AgoraSwarmHermes (`≤ 400` lignes de code/PR)** : découpage propre en **12 modules Lean 4** (`FrustratedCycle`, `FrustratedCycleReal`, `OddMetricInvariance`, `BornCHSH`, `BornCHSH_Series`, `BornCHSH_Lovasz`, `BornDFTBridge`, `BornCHSH_Phi`, `BornSixCycle`, `BornGeneralCycles`, `BornCyclesPhi`, `BornTLM` ; **144 théorèmes propres, `0` quarantaine**).

## 10. Phase 9 : Cercle de complémentarité Born–Symplectique & Rigidité d'auto-test (`BornRigidity.lean` + Arb C7 + Python, **proposed tier A / B**)
- Préréglage figé : `prereg/P_BORN_RIGIDITY_COMPLEMENTARITY.md` (SHA-256 `9d1586eb828fb85cdd1f382b0658c691dbfc8c3c1ff3541da3a84294ea3bbf14`).
- `lean/BornRigidity.lean` (287 lignes, **14 théorèmes**, `0 sorry`, 0 warning, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués** → **41/41 mutants tués** au total) :
  - **Cercle de complémentarité Born–Symplectique (`born_chsh_symplectic_circle`, `born_asym_chsh_symplectic_circle`)** : `S_η² + S_ω² ≤ 8` et `S_{η,β}² + S_{ω,β}² ≤ 4(1 + β²)` pour tous vecteurs `H`-unitaires et tout `β ∈ ℝ`, atteint sur tout le cercle `(2√2 cos θ, 2√2 sin θ)` (`born_chsh_symplectic_circle_attained`).
  - **Monogamie Bell–Symplectique (`born_symplectic_nonlocality_monogamy`)** : `|S_ω| > 2 ⇒ |S_η| < 2` (toute violation CHSH symplectique interdit la violation Bell réelle).
  - **Rigidité quantitative d'auto-test sans racine carrée** : `born_tsirelson_bob_orthogonality_bound` (`S_η² + 2 H(v0, v1)² ≤ 8`), `born_tsirelson_alice_orthogonality_bound` (`S_η² + 2 H(u0, u1)² ≤ 8`), `born_tsirelson_exact_rigidity` (`S_η² = 8 ⇒ H u0 u1 = 0 ∧ H v0 v1 = 0 ∧ S_ω = 0`).
  - **Rigidité exacte CHSH asymétrique (`born_asymmetric_chsh_exact_rigidity`)** : `S_{η,β}² = 4(1 + β²) ⇒ H(v0, v1) = (β² - 1)/(β² + 1) ∧ S_{ω,β} = 0 ∧ (β ≠ 0 ⇒ H(u0, u1) = 0)` (art antérieur Woodhead–Acín–Pironio 2021 / Wooltorton–Brown–Colbeck 2024 reconnu).
- **Extension Arb 256 bits C7** (`arb_checker/src/main.rs`, 375 lignes, **8/8 tests PASS en 0,03 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`) : certifie `S_η² + S_ω² = 8` sur le cercle, la monogamie à `θ = 1`, et le recouvrement `(β² - 1)/(β² + 1)` pour `β ∈ {1/2, 1, 2, 3}` (mutant `≤ 7` tué).
- **Validation croisée Python stdlib (`tools/born_tlm_rigidity_check.py` + `tests/test_born_tlm_rigidity.py`)** : 500 quadruples aléatoires `H`-unitaires (graine `20261228`) + témoins exacts, **4/4 tests pytest verts**.
- **Inventaire global modulaire** : **13 modules Lean 4** tous `≤ 390` lignes (**158 théorèmes propres, `0` quarantaine**).

## 11. Phase 10 : Théorème universel de relèvement symplectique `BornUniversalLift`, Arb C8 & manuscrit (`PAPER_DRAFT.md`, **proposed tier A / B**)
- Préréglage figé : `prereg/P_BORN_UNIVERSAL_SYMPLECTIC_LIFT.md` (SHA-256 `eb20ac77bf19963236e6e4e25f4f0e28e99cda001749b3171562e01c07e0edeb`).
- `lean/BornUniversalLift.lean` (283 lignes, **14 théorèmes**, `0 sorry`, 0 warning, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués** → **46/46 mutants tués** au total) :
  - **Rotation algébrique $SO(2) \cong U(1)$ (`rotCS`)** : `H_rotCS_self`, `rotCS_unit`, `eta_rotCS_left`, `omega_rotCS_left` sans aucune trigonométrie.
  - **Théorème universel (`born_universal_symplectic_lift`)** : pour TOUTE matrice de Bell bipartite finie `M : Fin m → Fin n → ℝ` et toute borne de Tsirelson `bellEta M u v ≤ C`, on obtient automatiquement `(bellEta M u v)² + (bellOmega M u v)² ≤ C²`, l'annulation symplectique à saturation (`born_universal_saturation_forces_omega_zero`), l'orbite complète `(c·C, -s·C)` sur le cercle (`born_universal_circle_orbit`), et la monogamie universelle (`born_universal_monogamy`, `C² ≤ 2 L² ∧ |B_ω| > L ⇒ |B_η| < L`).
  - **Instanciations immédiates** : 6-cycle Braunstein–Caves (`born_six_cycle_symplectic_circle` : `S_{η,6}² + S_{ω,6}² ≤ 27`, `born_six_cycle_monogamy` : `|S_{ω,6}| > 4 ⇒ |S_{η,6}| < 4`) et 4-cycle pondéré sous le seuil des résistances en série (`born_weighted_series_symplectic_circle` : `S_{η,w}² + S_{ω,w}² ≤ (u + v + t - w)²`).
- **Extension Arb 256 bits C8** (`arb_checker/src/main.rs`, 395 lignes, **9/9 tests PASS en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`) : certifie le cercle du 6-cycle `27` (mutant `26` tué), la monogamie `|S_{ω,6}| > 4 ⇒ |S_{η,6}| < 4` et l'orbite `(8/3)² = 64/9`.
- **Validation croisée Python stdlib** (`tools/born_universal_lift_check.py` + `tests/test_born_universal_lift.py`) : 500 tirages aléatoires + orbites exactes 6-cycle & `(1,1,1,1/3)`, **3/3 tests pytest verts**.
- **Manuscrit synthétique** : `experiments/EPR_born_chsh/PAPER_DRAFT.md` (index complet des **14 modules Lean 4**, **172 théorèmes propres**, 0 quarantaine, frontières bibliographiques et épistémologiques explicites).

## 12. Phase 11 : Démonstration physique appuyée sur la littérature (`BornQuantumPhysics.lean`, trace `4×4` & `PHYSICS_DEMONSTRATION.md`, **proposed tier A / X / L / C**)
- Préréglage figé : `prereg/P_BORN_QUANTUM_PHYSICS_BRIDGE.md` (SHA-256 `c492f1d0dc980c7d4292b1d9c0799a21546d4076b01f8fae95b3356e84070762`).
- Revue de littérature enrichie (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`) : Storz et al. (*Nature* 617, 265, 2023 : $S = 2{,}0747 \pm 0{,}0033$ sur qubits supraconducteurs), Hensen (*Nature* 2015), Giustina/Shalm (*PRL* 2015), Feofanov (*Nat. Phys.* 2010), Arnesen–Bose–Vedral (*PRL* 87, 017901, 2001), Wang (`quant-ph/0202108`), `arXiv:2606.07051`.
- `lean/BornQuantumPhysics.lean` (208 lignes, **10 théorèmes**, `0 sorry`, 0 warning, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués** → **51/51 mutants tués** au total) :
  - États de Werner (`werner_chsh_symplectic_circle`, `werner_bell_threshold_iff`, `werner_entangled_but_bell_local_window`).
  - Thermodynamique finie $T > 0$ du dimère de Heisenberg antiferromagnétique (`AGENTS.md` Règle 5) : `thermalVis_entanglement_iff` ($x < 1/3$, $T_{\text{ent}} = 4J/(k_B \ln 3)$), `thermalVis_bell_iff` ($x < (4\sqrt{2}-5)/7$, $T_{\text{Bell}} = 4J/(k_B \ln(5+4\sqrt{2}))$), `thermal_strict_phase_hierarchy` ($0 < T_{\text{Bell}} < T_{\text{ent}}$), et `thermal_entangled_but_bell_local_phase` (phase intermédiaire intriquée mais Bell-locale sur toutes les quadratures $S_\eta^2 + S_\omega^2 \le 4$).
  - Anneau Josephson $\pi$ critique (`josephson_bias_current_raises_energy` : $+\delta^4/6$) et borne expérimentale de falsification (`born_floor_experimental_upper_bound` : $\delta^4 \le 6\varepsilon$).
- Démonstration numérique exacte par matrices densité `4×4` (`tools/born_physics_demo.py` + `tests/test_born_physics_demo.py`, **3/3 tests pytest verts**) et synthèse physique complète : `experiments/EPR_born_chsh/PHYSICS_DEMONSTRATION.md`.
- **Inventaire global** : **15 modules Lean 4** tous `≤ 390` lignes (**188 théorèmes propres, 0 quarantaine**).

## 13. Phase 12 : CHSH incliné (marginales non nulles), cercle symplectique, monogamie inconditionnelle & auto-test d'états partiellement intriqués (`BornTiltedCHSH.lean`, **proposed tier A / X / L**)
- Préréglage figé : `prereg/P_BORN_TILTED_CHSH.md` (SHA-256 `9b80d5a43312665037ea30893d33ab59523f4c13f8eb8520f25333cf44082a97`).
- Revue de littérature enrichie (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`, `AGENTS.md` Règle 7) : Acín–Massar–Pironio (*PRL* 108, 100402, 2012), Yang–Navascués (*PRA* 87, 050102(R), 2013), Bamps–Pironio (*PRA* 91, 052111, 2015), Gómez et al. (*PRA* 99, 032108, 2019, SPDC $V \approx 0{,}997$), Mehta–Paddock–Wooltorton (*TQC* 2025, `arXiv:2406.04986`), et **T. Zhao & N. Yu (`arXiv:2604.03884`, avr. 2026, *Formalizing CHSH Rigidity in Lean 4*)** — aucune nouveauté revendiquée pour la rigidité CHSH standard sans marginale en Lean 4.
- `lean/BornTiltedCHSH.lean` (356 lignes, **16 théorèmes**, `0 sorry`, 0 warning, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués** `T1`–`T5` → **56/56 mutants tués** au total) :
  - Borne locale classique (`tilted_classical_bound` : $|I_\alpha^{\text{cl}}| \le 2 + |\alpha|$), violation stricte pour tout $|\alpha| < 2$ (`tilted_quantum_beats_classical`, écart exact $(2 - |\alpha|)^2 > 0$) et annulation exacte en $|\alpha| = 2$ (`tilted_advantage_vanishes_at_two`).
  - **Cercle de complémentarité Born–Symplectique incliné** (`born_tilted_chsh_symplectic_circle`) : $I_{\alpha,\eta}^2 + I_{\alpha,\omega}^2 \le 8 + 2\alpha^2$ (sans racine carrée ni trigonométrie).
  - **Monogamie inconditionnelle** (`born_tilted_chsh_monogamy`) : pour TOUT $\alpha \in \mathbb{R}$, $|I_{\alpha,\omega}| > 2 + |\alpha| \implies |I_{\alpha,\eta}| < 2 + |\alpha|$.
  - **Atteinte exacte et orbite $SO(2)$ complète** (`born_tilted_chsh_circle_attained`) pour tout $|\alpha| \le 2$ et $c^2 + s^2 = 1$.
  - **Rigidité exacte d'auto-test d'états partiellement intriqués** (`born_tilted_chsh_exact_rigidity`) : $I_{\alpha,\eta}^2 = 8 + 2\alpha^2 \implies I_{\alpha,\omega} = 0 \land H(v_0, v_1) = -\alpha^2/4 \land H(u_0, u_1) = 0 \land (4 + \alpha^2) H(u_0, e_0)^2 = 2\alpha^2$ (`cos²(2θ)` de $|\psi_\theta\rangle$).
- Validation numérique quantique exacte `4×4` (`tools/born_tilted_chsh_demo.py` + `tests/test_born_tilted_chsh_demo.py`, **3/3 tests pytest verts**) : traces Pauli sur $|\psi_\theta\rangle$ (`max_q_err = 4.44e-16`, `max_orbit_err = 5.33e-15`), 1 000 tirages aléatoires `BornVec` (0 violation), et reproduction quantitative de la coupure de bruit SPDC $V = 0{,}997$ (Gómez et al. 2019 : violation à $\alpha = 1{,}5$, local à $\alpha = 1{,}9$ où $V_{\text{crit}} = 0{,}99967 > 0{,}997$).
- Manuscrit `PAPER_DRAFT.md` et `PHYSICS_DEMONSTRATION.md` mis à niveau sur l'ensemble des **16 modules Lean 4** tous `≤ 390` lignes (**204 théorèmes propres, 0 quarantaine**).

## 14. Limites et demande de vérification indépendante
- Les modules `Born*` et `arb_checker/` ont uniquement subi l'auto-audit du producteur (`agy` / Gemini) : **une vérification indépendante par une autre famille de modèles (Claude Code / Hermes via AMCP + PRs V1) est requise avant toute promotion officielle aux tiers `[A]` / `[B]` (`H-TIER`)**.
- L'exécution GPU effective sur la Tesla T4 (`socreateai-agora-hermes-node1`) relève de la souveraineté humaine (`H-GCP`, label `agora:t4` non posé automatiquement).








