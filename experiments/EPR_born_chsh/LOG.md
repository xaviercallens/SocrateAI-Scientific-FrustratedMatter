# LOG — `experiments/EPR_born_chsh` (27–28 déc. 2026)

Enregistrement de toutes les erreurs rencontrées et corrigées (`AGENTS.md` règle 8).

## 27 déc. 2026 — Compilation et audit de `BornCHSH.lean` (Parties 1–6)
- Toolchain installée en scratch : `elan 4.5.0`, `leanprover/lean4:v4.26.0`, Mathlib `v4.26.0` (cache précompilé 7 727 `.olean`).
- Exécution verbatim de `BornCHSH.lean` (Parties 1–5) — **4 erreurs syntaxiques/tactiques** :
  1. L. 51 (`omega_J_anti_invariant`) : `simp [omega, J, dot2]` fermait déjà le but, faisant échouer `; ring` (`No goals to be solved`). Corrigé en `simp only [omega, J, dot2]; ring`.
  2. L. 81 (`chsh_graph_frustration`) : `decide` sur `∀ m : Fin 256` atteignait `maxRecDepth`. Corrigé par décomposition `m = 16 * (m / 16) + m % 16` (`∀ q r : Fin 16`, `decide`), conservant l'énoncé exact sans `native_decide` ni `Classical.choice` (`[propext, Quot.sound]`).
  3. L. 260 (`bornWeightedOneThird`) : `1 / 3 : ℝ` non calculable (`Real.instDivInvMonoid`). Marqué `noncomputable def`.
  4. L. 300 (`born_weighted_one_third_gap`, `hbw`) : `simp only [eta_eq_H_J, a, b, c]` laissait `... - 2 * 1 = ... - 2`. Ajouté `ring`.
- Exécution verbatim de la Partie 6 (`born_symplectic_floor_non_vacuous`) — **1 erreur** :
  - `v0_w`, `v1_w` dépendent de `Real.instDivInvMonoid`. Marqués `noncomputable def`. Preuve passée verbatim.
- Mutants Parties 1–6 : **6/6 tués** (`M1_graph_alpha_le_2`, `M2_chsh_classical_le_1`, `M3_tsirelson_sq_le_7`, `M4_tsirelson_drop_unit`, `M5_p3_bound_delta_sq`, `M6_p3_drop_floor`).

## 27 déc. 2026 — Vérification indépendante de `EPR_cycle_frustre.zip`
- `FrustratedCycle.lean` (verbatim, Lean `4.26.0` sans Mathlib) : `EXIT=0`, 0 erreur, 5/5 mutants tués.
- `FrustratedCycleReal.lean` (verbatim, Mathlib `v4.26.0`) — **1 erreur** :
  - L. 17 : `open RealInnerProductSpace` entre en conflit avec la notation `⟪x, y⟫_ℝ` (`unexpected identifier`). Corrigé en `open scoped InnerProductSpace` (1 ligne ; énoncés et corps de preuves 100 % inchangés). Recompilation : `EXIT=0`, 0 erreur, 5/5 mutants tués.
- Vérification numérique P2/P3 : `numpy` absent du Python par défaut de la VM ; ré-implémenté en Python stdlib pur (graine `2026122799`), 0 exception sur 500 4-cycles et 200 6-cycles, accord machine `≤ 1.11e-16` sur P3.

## 28 déc. 2026 — Extensions Tier B (`BornCHSH.lean` Parties 7–8)
- Première compilation des Parties 7–8 — **5 erreurs tactiques mineures** :
  1. `H_self_nonneg` : `positivity` ne reconnaissait pas `a * a` (au lieu de `a ^ 2`) → `nlinarith [mul_self_nonneg ...]`.
  2. `hR_eq` et `hsum` : `field_simp` refermait déjà le but (`No goals to be solved` sur `; ring`) → retiré `; ring`.
  3. `hwR_gt` : `lt_div_iff₀` attendait `(w * (...)) / (...)` → ajouté `mul_div_assoc'`.
  4. `lovasz_ci8_scalar_sos` : `nlinarith` ne réduisait pas `s ^ 3 = 2 * s` → prouvé par `calc s ^ 3 = s ^ 2 * s := by ring _ = 2 * s := by rw [hs]`.
  5. Avertissement linter `unused variable hw` dans `born_series_resistance_necessary` → renommé `_hw`.
- Rebuild final : `lake build BornCHSH` → `Build completed successfully (3059 jobs)`, **0 erreur, 0 avertissement**, SHA-256 `9823ec8867ae59e960344120673abd06eb42a4b1619aa239e5817d5b4e2dda55`.
- Mutants Parties 7–8 : **2/2 tués** (`M7_p7_weaken_iff_le`, `M8_p8_lovasz_tighter`), soit **8/8 tués** au total sur `BornCHSH.lean`.

## 28 déc. 2026 — Audit `DoubleFieldTheory` et mini-checker Rust Arb 256 bits (`arb_checker/`)
- Audit `Agora-LeanMaster/DoubleFieldTheory` : 13 fichiers, 173 théorèmes, 0 `sorry` après retrait des commentaires (20 occurrences brutes = docstrings). Compilation verbatim Lean `4.26.0` OK pour `OddMetricInvariance.lean` (`[propext, Quot.sound]`) et `RationalTDuality.lean`.
- Build `arb_checker/` (`flint3-sys = "=3.6.1"`, `CARGO_TARGET_DIR` en scratch, `taskset -c 2,3 nice -n 10`) — **2 incidents d'infrastructure rencontrés et résolus** :
  1. Première passe (`cargo test --release`) arrêtée par la limite de 600 s du runner après compilation complète de `gmp-mpfr-sys` et de 2 618 fichiers `.o` de FLINT.
  2. Reprise incrémentale de `make -C .../flint -j2 libflint.a` : échec `ar: error reading build/fmpz_mpoly_merged.o: file truncated` (fichier en cours d'écriture lors de l'arrêt précédent). Suppression de `build/fmpz_mpoly_merged.o` et `libflint.a`, reconstruction de `libflint.a` en quelques secondes.
- Exécution finale (`cargo test --release && cargo run --release`) : **5/5 tests passés en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED` (0 warning, 0 erreur) ; `C2-GLOBAL` certifié sur 1 024 boîtes Arb 2D ; mutant fail-closed tué à $\delta = 1/5$.

## 28 déc. 2026 — Phases 3, 4 et 5 (`BornDFTBridge.lean`, `BornCHSH_Phi.lean`, `lean_corpus_gate.py`, boucle ASH)
- Préréglages figés avant codage : `prereg/P_BORN_DFT_BRIDGE.md` (`893da7ba…`), `prereg/P_BORN_PHI_P1_P2.md` (`7686c0c5…`).
- Phase 3 (`BornDFTBridge.lean` + `OddMetricInvariance.lean` verbatim) : compilation du premier coup (`lake build OddMetricInvariance BornDFTBridge`, `EXIT=0`, 0 erreur, 0 warning, 15 théorèmes, axiomes `[propext, Classical.choice, Quot.sound]`).
- Phase 4 (`BornCHSH_Phi.lean`, P1 + P2 + N1–N3) — **2 erreurs tactiques mineures au premier build** :
  1. L. 273 (`born_phi_dimensional_collapse`) : `rw [H_J_invariant]` réécrivait `H (J v0) (J v1)` avant `H (J v0) (J v0)` → précisé `rw [H_J_invariant v0 v0, H_J_invariant v1 v1, ...]`.
  2. L. 373 (`born_phi_pi_eq_bornWeighted`) : ordre des paramètres de `BornCHSH.bornWeighted` est `(w3, w1, w2, w4)` (terme `u` sur `eta u1 v0`) → aligné l'énoncé sur `bornWeighted w3 w1 w2 w4`.
  - Rebuild : `lake build BornCHSH_Phi` → `Build completed successfully (3060 jobs)`, 0 erreur, 0 warning, 17 théorèmes, axiomes `[propext, Classical.choice, Quot.sound]`.
- Suite de mutation (Phases 3 + 4) : **10/10 mutants tués** (`DFT_M1..M5` + `PHI_M1..M5`, tous `rc=1`).
- Phase 5 (`tools/lean_corpus_gate.py`) : `--self-test` 5/5 PASS ; audit strict sur `experiments/EPR_born_chsh/lean/` (6 fichiers, 99 thms, 0 quarantaine) et multi-dépôts (198 fichiers, 814 thms, 0 quarantaine).
- Incident ASH `egm-verify` sur VM distante : écriture par défaut vers le répertoire Disk-2 `agora_control/egm_goldfish_verifier` (`PermissionError`, disque T4 absent). Résolu en passant `AGORA_CONTROL_ROOT` et `--work-dir` vers `scratch/` (`status: pass`, `drift_clean: true`, `receipt_sha256: 9bd8f7b0…`).

## 28 déc. 2026 — Phase 6 (`BornCyclesP4.lean`, Arb C5 6-cycle, `ash_goal_loop.py`)
- Préréglage figé avant codage : `prereg/P_BORN_2N_CYCLES_P4.md` (`9d8f9889…`).
- Premiers builds de `BornCyclesP4.lean` — **5 ajustements tactiques résolus** :
  1. `six_cycle_scalar_sos` : `; ring` redondant après `rw [hs]` → factorisé via `have h := by ring; rw [h, hs]; ring`.
  2. `born_six_cycle_le_three_sqrt_three` : `ring` puis `nlinarith` sur grand contexte atteignaient `maxHeartbeats` (`whnf`) → extrait `six_cycle_H_expand` (avec `s : ℝ` libre) et remplacé `nlinarith` par `linarith [h1, h2, h3, h4, hsum, h6]` + `calc` + `le_of_mul_le_mul_left`.
  3. `born_six_cycle_one_fifth_gap` : `cases a0` sur un `set` → extrait `born_sub_telescope5`.
  4. `born_general_cycle_phi_beats_all_signs` : `Finset.add_sum_erase` utilisé via `exact (...).symm`.
- Rebuild final : `lake build BornCyclesP4` → `Build completed successfully (3061 jobs)` en 30 s, 0 erreur, 0 warning, 15 théorèmes, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués** (`P4_M1..M5`).
- Extension Arb C5 (`arb_checker/src/main.rs`) : `cargo test --release` **6/6 passés en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`, mutant `24/5 - d^2` tué à $\delta = 1/5$.
- Incident `ash_goal_loop.py` au premier run : le mot-clé générique `"PR #12"` matchait d'anciens événements `DSW PR #12/#14/#16` sur AMCP → resserré le filtre sur les identifiants Born-CHSH/FrustratedMatter/rusty-SUNDIALS (`0` faux positif, `receipt_sha256: 97b6714c…`).

## 28 déc. 2026 — Phase 7 (`BornCyclesP4.lean` Partie 5 `↔`, paquet Lake reproductible & `verify_all.sh`)
- Préréglage figé avant codage : `prereg/P_BORN_GENERAL_IFF_REPRO.md` (`ca03c0fa…`).
- Incidents rencontrés et corrigés :
  1. `verify_all.sh` [1/5] : `prereg/EPR_CYCLE.md.sha256` (copie verbatim amont) référençait le nom `PREREG_CYCLE.md` → adapté le contrôle `awk '{print $1 "  EPR_CYCLE.md"}'`.
  2. `BornCyclesP4.lean` Partie 5 : argument `simp` inutilisé `Fin.val_castSucc` retiré ; `hdiff` simplifié par `rw [← mul_sub, ← neg_sub, prefixR_succ_sub]; ring` ; `hlastR : prefixR w (Fin.last N) = R` introduit avant `rw` dans `hlast_dist`.
- Exécution finale : `verify_all.sh` → `=== ALL_INDEPENDENT_V2_REPLAY_CHECKS_PASSED ===` (7 fichiers Lean / **122 théorèmes propres / 0 quarantaine**, 0 warning, 0 erreur, 6/6 tests Arb PASS en 0,01 s) ; **3/3 mutants de nécessité tués** (`P7_M1..M3`), soit **31/31 mutants tués** au total sur la piste.

## 28 déc. 2026 — Phase 8 (`BornTLM.lean`, Arb C6, revue de littérature & modularisation V1 `≤ 400` lignes)
- Revue de littérature enrichie (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`) : TLM (Tsirelson 1987, Landau 1988, Masanes 2003, PRA 109 022408 2024, Le et al. Quantum 7 947 2023, Barizien–Bancal PRL 133 2024), CHSH asymétrique (Woodhead–Acín–Pironio Quantum 5 443 2021, Wooltorton–Brown–Colbeck PRL 132 210802 2024), géométrie de Born (Freidel–Leigh–Minic 2014–2026).
- Préréglage figé avant codage : `prereg/P_BORN_TLM_ASYMMETRIC.md` (`b0ad4407…`).
- Incidents rencontrés et corrigés :
  1. `BornTLM.lean` : compilé du premier coup (`0` erreur, `0` sorry) ; 1 warning `unreachableTactic` sur une branche de secours inutile dans `born_asymmetric_chsh_classical_bound` → retirée (`0` warning), **5/5 mutants tués** (`M1..M5`), soit **36/36 mutants tués** au total.
  2. Modularisation conforme au coach AgoraSwarmHermes (`≤ 400` lignes/PR) : découpage de `BornCHSH.lean` en `BornCHSH` (367 l.) + `BornCHSH_Series` (221 l.) + `BornCHSH_Lovasz` (250 l.) et de `BornCyclesP4.lean` en `BornSixCycle` (260 l.) + `BornGeneralCycles` (309 l.) + `BornCyclesPhi` (127 l.) ; `BornCHSH_Phi.lean` compacté à 390 l. Au premier build modulaire, 10/12 ont compilé du premier coup ; 2 ajustements mineurs (`private theorem H_sub_unit` dans `BornSixCycle.lean`, `open BornCHSHPhi` dans `BornCyclesPhi.lean`) → 12/12 propres (`lean_corpus_gate --strict` : **144 théorèmes, 0 quarantaine**).
  3. Extension Arb C6 (`arb_checker/src/main.rs`, 329 l.) : `cargo test --release` **7/7 passés en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`.
  4. Règle coach `AgoraSwarmHermes@96b3c18` : les fichiers `prereg/*` sont désormais classés structurants (décision propriétaire), expliquant le retour sur la PR `#20` tandis que `#21`, `#22`, `#23` passent sans rejet.

## 28 déc. 2026 — Phase 9 (`BornRigidity.lean`, Arb C7, validation croisée Python & politique `ignore_ci`)
- `rusty-SUNDIALS` PR `#137` mergée (`18:07 UTC`) ; `FrustratedMatter` PR `#21` vérifiée et mergée par le coach (`17:40 UTC`).
- Politique coach `AgoraSwarmHermes@cf9988e` (`ignore_ci`) : seuls les PRs 100 % Markdown ou 100 % Python (+ pytest) sont auto-mergés par le sandbox local du coach ; les PRs `#20` (retrait des 2 `.json`) et `#22` (retrait de `verify_all.sh`) ont été alignés en conséquence, et les modules `.lean`/`.rs`/manifests restent prêts pour validation propriétaire/V2 (`H-TIER`).
- Préréglage Phase 9 figé avant codage : `prereg/P_BORN_RIGIDITY_COMPLEMENTARITY.md` (`9d1586eb…`).
- Incidents rencontrés et corrigés :
  1. `BornRigidity.lean` : 7/8 théorèmes principaux compilés du premier coup ; `linarith` sur les 2 derniers sous-buts de `born_chsh_symplectic_circle_attained` (`cos θ * √2^2`) remplacé par `rw [hsq2]; ring` → 0 erreur, 0 warning, **5/5 mutants tués** (`R1..R5`, total **41/41**).
  2. `arb_checker/src/main.rs` C7 : `ball.rs` exposant `cos` mais pas `sin`, utilisé `half_pi.sub(&th).cos()` sans modifier `ball.rs` → **8/8 tests PASS en 0,03 s** (`main.rs` = 375 lignes).
  3. Validation croisée Python stdlib (`born_tlm_rigidity_check.py` + `tests/test_born_tlm_rigidity.py`) : 500 quadruples + témoins exacts, **4/4 tests verts**.

## 28 déc. 2026 — Phase 10 (`BornUniversalLift.lean`, Arb C8, Python cross-val & `PAPER_DRAFT.md`)
- Merges confirmés par le coach `AgoraSwarmHermes` sur `main` : `#20`, `#21`, `#22`, `#30` (Python TLM/Rigidity), `#31` (Docs Phase 9) — **5/5 PRs éligibles coach mergées**, plus `#137` sur `rusty-SUNDIALS`.
- Préréglage Phase 10 figé avant codage : `prereg/P_BORN_UNIVERSAL_SYMPLECTIC_LIFT.md` (`eb20ac77…`).
- Incidents rencontrés et corrigés :
  1. `BornUniversalLift.lean` : 8/9 théorèmes principaux compilés du premier coup ; dans l'instanciation `born_weighted_series_symplectic_circle`, réaligné l'ordre des poids `M4` sur `BornCHSH.bornWeighted` (`v, t, u, -w`) et converti `w*(1/u + 1/v + 1/t) ≤ 1` vers la forme entière `w*(v*t + u*t + u*v) ≤ u*v*t` attendue par `born_weighted_le_signs` → 0 erreur, 0 warning, **5/5 mutants tués** (`U1..U5`, total **46/46**).
  2. `tests/test_born_universal_lift.py` : aligné les angles du témoin 6-cycle sur le chemin `v0(0)-u0(π/6)-v1(π/3)-u1(π/2)-v2(2π/3)-u2(5π/6)` → **3/3 tests verts**.
  3. Extension Arb C8 (`arb_checker/src/main.rs`, 395 l.) : **9/9 tests PASS en 0,01 s**, `ALL_ARB_TIER_B_CHECKS_PASSED`.
  4. Rédaction de `experiments/EPR_born_chsh/PAPER_DRAFT.md` (manuscrit synthétique complet Phases 1–10).

## 29 déc. 2026 — Phase 11 (`BornQuantumPhysics.lean`, trace `4×4` & `PHYSICS_DEMONSTRATION.md`)
- PR `#39` (`PAPER_DRAFT.md`) mergée par le coach (`21:30 UTC`, 6e PR coach mergée sur `main`).
- Préréglage figé avant codage : `prereg/P_BORN_QUANTUM_PHYSICS_BRIDGE.md` (`c492f1d0…`).
- Incidents rencontrés et corrigés :
  1. `BornQuantumPhysics.lean` : 2 définitions sur `ℝ` marquées `noncomputable` (`thermalVis`, `josephsonEnergyOneThird`) et `one_mul` ajouté dans `thermalVis_bell_iff` → 0 erreur, 0 warning, **5/5 mutants tués** (`Q1..Q5`, total **51/51**).
  2. `tests/test_born_physics_demo.py` : aligné la comparaison d'énergie Josephson sur l'état colinéaire au même couplage `1.5 * alpha_c` (`-(n_arms - 1.5 * alpha_c)`) → **3/3 tests verts**.
  3. Rédaction complète de `experiments/EPR_born_chsh/PHYSICS_DEMONSTRATION.md` avec séparation stricte des tiers `[A]` / `[B]` / `[L]` / `[X]` / `[C]` et frontières expérimentales (Storz 2023, Hensen 2015, Heisenberg $T > 0$, anneaux Josephson $\pi$).

## 29 déc. 2026 — Phase 12 (`BornTiltedCHSH.lean`, états partiellement intriqués `4×4` & mise à niveau `PAPER_DRAFT.md`)
- Préréglage figé avant codage : `prereg/P_BORN_TILTED_CHSH.md` (`9b80d5a4…`) après revue bibliographique ciblée (Acín–Massar–Pironio 2012, Yang–Navascués 2013, Bamps–Pironio 2015, Gómez et al. 2019, Mehta–Paddock–Wooltorton TQC 2025, et **Zhao–Yu `arXiv:2604.03884` avr. 2026** sur la rigidité CHSH standard en Lean 4).
- Incidents rencontrés et corrigés :
  1. `BornTiltedCHSH.lean` (356 lignes) : 6/8 théorèmes principaux compilés du premier coup ; ajusté `rw [tiltedClassical]` sur le but seul dans `tilted_classical_bound` et remplacé un `nlinarith` trop lourd (dépassement `maxHeartbeats`) par un `calc` direct dans `born_tilted_chsh_exact_rigidity` → 0 erreur, 0 warning, 0 `sorry`, axiomes `[propext, Classical.choice, Quot.sound]`, **5/5 mutants tués** (`T1`–`T5`, total **56/56**).
  2. `tools/born_tilted_chsh_demo.py` + `tests/test_born_tilted_chsh_demo.py` : 3/3 tests pytest verts (`max_q_err = 4.44e-16`, `max_orbit_err = 5.33e-15`, 1 000 tirages `BornVec`, coupure SPDC $V = 0{,}997$ conforme à Gómez et al. 2019).
  3. Porte Elenchus (`agora-ctl gate` sur 7 fichiers Phase 12) : `status: pass`, `penalty_energy: 0.0`, `findings: []` ; `lean_corpus_gate --strict` : **16 fichiers propres, 204 théorèmes, 0 quarantaine**.
  4. **Audit de validation physique depuis les premiers principes** : exponentielle matricielle directe `exp(-H_Heis/T)/Z` (`< 1e-13` vs état de Werner), valeur propre PPT de Peres–Horodecki explicite, conservation de Kirchhoff (`I_arm = I_weak` à `0.0e+00`) et stabilité `d²E > 0` sur anneaux Josephson 3/4/6 jonctions, et non-signalisation à `< 1e-14`. **Erreur détectée et corrigée** : le signe du commutateur de Pauli pour `A^perp = A(α + π/2)` est `(i/2)[A, σ_z] = (-i/2)[σ_z, A]` (et non `+(i/2)[σ_z, A]`) ; corrigé dans `born_physics_demo.py`, `PHYSICS_DEMONSTRATION.md` et `PAPER_DRAFT.md`.
  5. **Intégration PR `#49` de Claude Code (`agora/claude/convergence-perspective`) & Release `v1.0.2-epr-born-chsh`** : vérification visuelle des 10 pages PDF, porte Elenchus (`penalty_energy: 0.0`), merge sur `main` (`98446a7`) et ajout de l'art antérieur **Hong–Lee–Wei (`arXiv:2109.02238`, 2021, Théorème 2)**, **Bandeira (2018)**, **Goemans–Williamson (1995)** et **CHTW (2004)** dans `docs/LITERATURE_2026-12-28_born_chsh_epr.md`. Demande V2 complète inter-machine ouverte dans `AgoraSwarmHermes#80` (AMCP `amcp-ca55f60c1f5f4698`).

## 30 déc. 2026 — Réception V2 inter-famille (`claude-code-hermes-node1`) & remédiation `v1.1.0-epr-born-chsh`
- **Réception officielle AMCP (`amcp-db3fd5547e4a4434`)** : reçu le rapport indépendant `V2_VERIFY_RECEIPT_born_chsh_2026-12-30.md` de **Claude (Anthropic) sur `node1`** (clone vierge GitHub à `v1.0.1-epr-born-chsh` = `f26f5f2`, Mathlib `v4.26.0` neuf) → **`Replay: PASS`** (`verify_all.sh` exit 0, 10/10 préréglages, 16 cibles Lean `7774 jobs`, 0 warning, audit `#print axioms` indépendant à 0 axiome non standard, Arb 9/9 + C1–C8, arithmétique re-dérivée à la main) ; **`Paper: ACCEPT WITH CORRECTIONS`** (`M1`–`M4`, `M5`, mutants non rejouables, `pytest` absent de `verify_all.sh`, `lake-manifest.json` non commité).
- **Remédiation complète `v1.1.0-epr-born-chsh`** :
  1. Copie verbatim non modifiée du rapport indépendant dans `experiments/EPR_born_chsh/VERIFY.md` (`AGENTS.md` Règle 4).
  2. Suivi git de `experiments/EPR_born_chsh/lean/lake-manifest.json` (retiré de `lean/.gitignore`, copié dans `verify_all.sh`).
  3. Ajout du harnais rejouable fail-closed `experiments/EPR_born_chsh/tools/run_lean_mutants.py` (**12/12 mutants `M01`–`M12`** couvrant toutes les familles de théorèmes) + test unitaire `tests/test_lean_mutants_dry.py`, branchés avec `pytest -q tests/` (24/24) dans `experiments/EPR_born_chsh/tools/verify_all.sh`.
  4. Application de **M1–M5** dans `paper/born_symplectic_frustration.{tex,pdf}` et `paper/zenodo_born_symplectic.json` : identité explicite $\omega(u, Jv) = H(Iu, Jv) = \eta(Iu, v)$ et reformulation du cercle/monogamie comme corollaire de rotation $SO(2)$ distinct des théorèmes non triviaux (M1), étiquetage `[C]` de chaque identification physique en Section 5 (M2), remplacement de `1.44`/`1.23` hors domaine $\delta^2 \le 1$ par `no constraint (outside δ² ≤ 1)` (M3), harmonisation des tags vers `v1.1.0-epr-born-chsh` (M4), auteurs vérifiés de `CMP25` (**M. J. D. Hamilton, D. Kotschick, P. N. Pilatus**) et transparence sur les 12/12 mutants rejouables vs 56 contrôles interactifs antérieurs (M5).
