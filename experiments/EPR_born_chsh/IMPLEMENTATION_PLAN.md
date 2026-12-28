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

## Phase 3 — Pont formel Lean 4 `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH.lean`
- **Constat d'audit (`AUDIT_DOUBLEFIELDTHEORY_BRIDGE.md`)** : les 13 fichiers de `DoubleFieldTheory` (173 théorèmes) ont **`0 sorry` en code**, et `OddMetricInvariance.lean` + `RationalTDuality.lean` compilent **verbatim sous Lean `4.26.0`**.
- **Module cible `BornDFTBridge.lean`** (après préréglage dédié) :
  1. Plongement `embed : GenVec2 → BornVec := fun u => ⟨(u.x1, u.x2), (u.p1, u.p2)⟩`.
  2. `embed_eta : (eta2 u v : ℝ) = BornCHSH.eta (embed u) (embed v)`.
  3. `embed_T1_T2_eq_J : embed (factorizedT1 (factorizedT2 u)) = BornCHSH.J (embed u)`.
  4. `omega_bShear_shift : omega (embed (bShear b u)) (embed (bShear b v)) = omega (embed u) (embed v) + 2 * b * (u.x1 * v.x2 - u.x2 * v.x1)` — démontrant formellement qu'un cisaillement $B$-field $O(2,2;\mathbb{Z})$ induit un plancher symplectique $\delta > 0$ activant P3.
  5. `bornCHSH_ODD22_compact_invariant` : invariance de `bornCHSHOf` sous le sous-groupe compact $O(2,2;\mathbb{Z}) \cap O(4)$.

## Phase 4 — Mécanisation Lean 4 de P1 et P2 ($\Phi \in (0, \pi)$, Partie 9 optionnelle)
- Préréglage avant codage ; formaliser en Lean 4 + Mathlib :
  - **P1** : pour tout $\Phi \in (0, \pi)$ et tous poids $(w_1, w_2, w_3, w_4) > 0$, il existe un déphasage $U(1)$ battant strictement la borne des signes réels $S^C(\Phi)$ (via paramétrisation stéréographique ou $\cos/\sin$ au premier ordre en $\sin \Phi > 0$).
  - **P2** : pour tout $z = x + iy$ avec $x^2 + y^2 \le 1$ et $\Phi \in (0, \pi)$, $f(x, y) \le f(x, -\sqrt{1 - x^2})$, certifiant $S_w^B(\Phi) = S_w^{U1}(\Phi)$.

## Phase 5 — Unification Lean & usine à preuves sur la **Tesla T4 GCP** (`socreateai-agora-hermes-node1`)
1. **Unification toolchain & cache partagé Disk-2** : migrer progressivement les dépôts actifs (`SocrateAI-Lean-Lib`, `Agora-LeanMaster`, `FrustratedMatter`, `Numerica`) vers **une toolchain stable unique** avec `ELAN_HOME` et cache Mathlib Azure partagés sous `/mnt/disks/disk-socrateai-local-1/lean_shared/` (~20 Go économisés).
2. **Corpus Lean 4 interne filtré au noyau (`0 sorry`, `lean_axioms_gate.py`)** :
   - Ingérer uniquement les modules vérifiés noyau (`SocrateAI-Numerica` 176 fichiers, `SocrateAI-Lean-Lib` 40+ modules, `DoubleFieldTheory` 173 thms, `QuantumComputing` 124 triplets, `FrustratedMatter` 57 thms, `ASH lean_ramp` 90 tâches).
   - Quarantaine stricte des ~595 lignes `sorry` (`NewDiscoveries`, `Lean-Verification`, `DualScale-Solver`, `rusty-SUNDIALS/*.lean`).
3. **Pile T4 (`<= 7 500 MiB` VRAM, `>= 4 300 MiB` libres, `SM 7.5` `Q4_K_M` / `FP16`)** :
   - Index RAG CPU (0 MiB VRAM) sur Mathlib4 + Lean-Workbook-Plus + corpus interne propre (Second Brain `Goal G3`, Loogle/LeanDojo).
   - Serveur tactique CPU (`Pantograph` / `LeanREPL` sur cœurs `2-7`).
   - Prover local 7B/8B `Q4_K_M` (`Goedel-Prover-V2-8B` ou `DeepSeek-Prover-V2-7B`) sous `GWAYA-Lite` (`keep_alive: 0`), évalué en **pass@k réel au noyau** (Wilson 95 % CI) sur `lean_ramp` (test) + sous-ensemble `MiniF2F-Lean4` avant toute promotion d'adaptateur.
