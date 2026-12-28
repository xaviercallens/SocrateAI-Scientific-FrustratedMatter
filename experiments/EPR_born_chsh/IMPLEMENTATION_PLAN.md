# Implementation Plan — Born-CHSH, `DoubleFieldTheory` Bridge, Veridials Arb Tier `[B]` & T4 Lean Corpus (28 Dec 2026)

Ce plan précise la feuille de route opérationnelle de `ROADMAP.md` (Track II), dans le strict respect de `AGENTS.md` (préréglage d'abord, `Producer != Verifier`, `H-TIER`, aucune nouveauté sans `docs/LITERATURE.md`).

---

## Phase 1 — Vérification croisée & certification des PRs ouvertes (immédiat)
- **Cibles** :
  - `xaviercallens/SocrateAI-Scientific-FrustratedMatter#12` (issue `[agora-loop]` `#13`, `BornCHSH.lean` Parties 1–8 + `FrustratedCycle*` + `arb_checker`).
  - `xaviercallens/rusty-SUNDIALS#137` (issue `[agora-loop]` `#138`, `examples/born_chsh_phase_a.rs` + `sundials-provenance` épinglé).
- **Livrable attendu de l'autre famille de modèles (Claude Code / Hermes via AMCP `amcp-5f5d2fccdbae48a1`)** :
  1. Rejeu indépendant `lake build BornCHSH`, `#print axioms` et mutants indépendants → `experiments/EPR_born_chsh/VERIFY.md`.
  2. Rejeu indépendant `cargo test --release` sur `arb_checker` et `cargo test -p examples --example born_chsh_phase_a`.
  3. Passage des issues `#13` et `#138` à `review` → `test` → `verification` (`--owner claude`), puis merge humain (`H-TIER`).

## Phase 2 — Mini-checker Rust Arb 256-bit Tier `[B]` (`experiments/EPR_born_chsh/arb_checker`)
- **Base réutilisée** : `SocrateAI-Numerica/phase3/c1_checker/src/ball.rs` (`flint3-sys = "=3.6.1"`, `PREC = 256` bits, arrondi vers l'extérieur, rationnels exacts FLINT `fmpq`) + wrappers `Ball::pi()`, `Ball::cos()`, `Ball::interval()`.
- **Enclosures certifiées Tier `[B]`** :
  - `C1` : $2 < 2\sqrt{2}$ (Tsirelson) et $3 < 2 + \sqrt{2} < 4$ (Lovász $\vartheta(Ci_8[1,4])$).
  - `C2` : $S_{\text{opt}}(\delta) = 2\sqrt{1-\delta^2} + \frac{2}{3}\sqrt{1+3\delta^2} < \frac{8}{3} - \frac{\delta^4}{6} < \frac{8}{3}$ pour $\delta \in \{1/5, 2/5, 3/5, 4/5, 1\}$ (et contenance exacte de $8/3$ en $\delta = 0$).
  - `C2-GLOBAL` : preuve assistée par ordinateur par subdivision rigoureuse ($32 \times 32 = 1\,024$ boîtes Arb 256-bit) couvrant **tout** le domaine $[-4/5, 4/5]^2$ à $\delta = 3/5$, certifiant $\sup_{(r_0,r_1)} F(r_0, r_1) < 8/3 - (3/5)^4/6$ sans trou d'échantillonnage.
  - `C3` : avantage strict P1 en $\Phi = \pi/2, w = 1/20$ au témoin rationnel $\theta = -3/100$ ($f(-3/100) > 3$).
  - `C4` : contrôle négatif N3 ($\delta = 1 \implies 4/3$) et mutant fail-closed ($8/3 - \delta^2$ rejeté en $\delta = 1/5$).
- **Frontière de confiance** : identique à `SocrateAI-Numerica/phase3/c1_checker` (Tier `[B]` proposé, ne remplace pas Lean Tier `[A]`, suppose Rust/FLINT/Arb corrects).

## Phase 3 — Pont formel Lean 4 `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH.lean` *(implémenté, proposed tier A — en attente V2)*
- **Préréglage figé** : `prereg/P_BORN_DFT_BRIDGE.md` (`.sha256`).
- **Constat d'audit (`AUDIT_DOUBLEFIELDTHEORY_BRIDGE.md`)** : les 13 fichiers de `DoubleFieldTheory` (173 théorèmes) ont **`0 sorry` en code**, et `OddMetricInvariance.lean` + `RationalTDuality.lean` compilent **verbatim sous Lean `4.26.0`**.
- **Module livré `lean/BornDFTBridge.lean`** (15 théorèmes, `0 sorry`, 5/5 mutants tués, axiomes standards) : `embed_eta`, `embed_T1_T2_eq_J`, `bornCHSH_factorizedT1/T2_invariant`, `omega_bShear_shift`, contrôles négatifs et `bShear_activates_symplectic_floor_P3` (`b = 0 ⇒ ω = 0`, `b = 1 ⇒ δ = 2/3 > 0`).

## Phase 4 — Mécanisation Lean 4 de P1 et P2 (`Φ ∈ (0, π)`, Partie 9) *(implémenté, proposed tier A — en attente V2)*
- **Préréglage figé** : `prereg/P_BORN_PHI_P1_P2.md` (`.sha256`).
- **Module livré `lean/BornCHSH_Phi.lean`** (17 théorèmes, `0 sorry`, 5/5 mutants tués, axiomes standards) :
  - **P1 (`born_phi_strict_advantage_open_interval`)** : pour tout $\Phi \in (0, \pi)$ et tous poids $(w_1, w_2, w_3, w_4) > 0$, un quadruple $U(1)$ bat strictement toutes les 16 assignations classiques $\pm 1$.
  - **P2 (`born_phi_dimensional_collapse`)** : pour tout $\Phi$ avec $\sin\Phi \ge 0$ et tout quadruple `BornVec` 4D, il existe un quadruple $U(1)$ de valeur $\ge$ ($S_w^B(\Phi) = S_w^{U1}(\Phi)$).
  - **Témoins négatifs N1–N3** : `Φ = 0`, `Φ = π` (coïncidence exacte avec `BornCHSH.bornWeighted`), `w4 = 0`.

## Phase 5 — Unification Lean & usine à preuves sur la **Tesla T4 GCP** (`socreateai-agora-hermes-node1`) *(porte d'hygiène & contrat ASH livrés ; run T4 soumis à `H-GCP`)*
1. **Porte d'hygiène corpus livrée (`tools/lean_corpus_gate.py` + `T4_LEAN_CORPUS_WORKFLOW.md`)** : scan sans commentaires (`--self-test` 5/5 PASS), **198 fichiers propres / 814 théorèmes / 0 quarantaine** sur `FrustratedMatter` + `SocrateAI-Numerica` + `DoubleFieldTheory`.
2. **Unification toolchain & cache partagé Disk-2 (sur T4 GCP)** : migrer progressivement les dépôts actifs (`SocrateAI-Lean-Lib`, `Agora-LeanMaster`, `FrustratedMatter`, `Numerica`) vers une toolchain stable unique avec `ELAN_HOME` et cache Mathlib Azure partagés sous `/mnt/disks/disk-socrateai-local-1/lean_shared/`.
3. **Quarantaine stricte** des ~595 lignes `sorry` (`NewDiscoveries`, `Lean-Verification`, `DualScale-Solver`, `rusty-SUNDIALS/*.lean`) via `lean_corpus_gate.py --strict`.
4. **Pile T4 (`<= 4 800 MiB` VRAM, `>= 4 300 MiB` libres, `07:00–16:59 UTC`, `gpu_lease.py`, label `agora:t4` sur décision propriétaire `H-GCP`)** : index RAG CPU (`Goal G3`), `Pantograph` / `LeanREPL` sur cœurs `2-7`, prover local 7B/8B `Q4_K_M` sous `GWAYA-Lite` évalué en pass@k réel au noyau (Wilson 95 % CI) sur `lean_ramp` + `MiniF2F-Lean4`.

## Phase 6 — Cycles généraux à $2n$ arêtes (P4), 6-cycle $3\sqrt{3}$, Arb C5 & pilote Goal-Loop ASH *(implémenté, proposed tier A / B — en attente V2)*
- **Préréglage figé** : `prereg/P_BORN_2N_CYCLES_P4.md` (`.sha256`).
- **Module livré `lean/BornCyclesP4.lean`** (15 théorèmes, `0 sorry`, 5/5 mutants tués, axiomes standards) : `born_general_cycle_series_resistance_le` (toute longueur $N$), 6-cycle Braunstein–Caves $3\sqrt{3}$ (`born_six_cycle_le_three_sqrt_three`, `born_six_cycle_attained`, `born_six_cycle_violates_classical`), seuil $w = 1/5$ et plancher symplectique P3 ($S \le 24/5 - \delta^4/10$ + non-vacuité), et révision P4 générale en $\Phi \in (0, \pi)$ (`born_general_cycle_phi_beats_all_signs`).
- **Extension Arb C5 (`arb_checker/src/main.rs`)** : 6/6 tests `cargo test --release` PASS (`3\sqrt{3}`, témoin 6-cycle P3, mutant `24/5 - \delta^2` tué).
- **Pilote Goal-Loop ASH (`tools/ash_goal_loop.py`)** : boucle locale autonome + lecture AMCP filtrée + coaching `agora-ctl route` + reçu SHA-256 (`H-TIER` et `H-GCP` préservés).

## Phase 7 — Équivalence exacte `↔` pour tout $N \ge 1$ & Paquet Lake reproductible *(implémenté, proposed tier A — en attente V2)*
- **Préréglage figé** : `prereg/P_BORN_GENERAL_IFF_REPRO.md` (`.sha256`).
- **`lean/BornCyclesP4.lean` Partie 5** : `born_general_cycle_series_resistance_necessary` et `born_general_cycle_series_resistance_iff` (projection stéréographique rationnelle sans racine carrée, 3/3 mutants tués, axiomes standards), portant la piste à **7 fichiers / 122 théorèmes / 0 `sorry`**.
- **Paquet Lake autonome & rejeu V2 en une commande** : `lean/lean-toolchain`, `lean/lakefile.toml`, `lean/.gitignore`, `tools/verify_all.sh` (`ALL_INDEPENDENT_V2_REPLAY_CHECKS_PASSED`).



