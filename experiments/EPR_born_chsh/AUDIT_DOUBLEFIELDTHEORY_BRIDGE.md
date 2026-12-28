# Audit précis de `Agora-LeanMaster/DoubleFieldTheory` pour le pont vers `BornCHSH.lean` (28 déc. 2026)

- **Dépôt audité** : `xaviercallens/SocrateAI-Scientific-Agora-LeanMaster` (`DoubleFieldTheory.lean` + 12 sous-modules dans `DoubleFieldTheory/`).
- **Toolchain source** : `leanprover/lean4:v4.34.0-rc2`, **librairie sans Mathlib** (`default_target` dans `lakefile.lean`).
- **Cible de pont** : `experiments/EPR_born_chsh/lean/BornCHSH.lean` (`leanprover/lean4:v4.26.0` + Mathlib `v4.26.0`, 44 théorèmes).

## 1. Inventaire statique (commentaires exclus) et compatibilité noyau Lean `4.26.0`

| Fichier | Théorèmes | `sorry` (code) | `admit` | `native_decide` | `axiom` | Statut pont `BornCHSH.lean` |
|---|---:|---:|---:|---:|---:|---|
| `DoubleFieldTheory.lean` | 0 | 0 | 0 | 0 | 0 | Point d'entrée (imports) |
| **`OddMetricInvariance.lean`** | **9** | **0** | **0** | **0** | **0** | **Pont direct — compile verbatim sous Lean `4.26.0` (`EXIT=0`, `[propext, Quot.sound]`, 0 `Classical.choice`)** |
| **`ODD22Matrix.lean`** | **41** | **0** | **0** | **0** | **0** | **Pont direct — groupe matriciel `O(2,2;ℤ)`, `IsODD22`, `bShift`, `tDual1`, `tDual2`, `isODD22_iff_eta2_invariant`** |
| **`RationalTDuality.lean`** | **27** | **0** | **0** | **0** | **0** | **Pont secondaire — compile verbatim sous Lean `4.26.0` (`EXIT=0`), `O(d,d;ℚ)` et contrôles négatifs** |
| `ODDIntegerClassification.lean` | 12 | 0 | 0 | 0 | 0 | Classification `O(d,d;ℤ)` |
| `GeneralizedGeometry.lean` | 8 | 0 | 0 | 0 | 0 | `GenVector` (1D), `ODD_Eta`, `CourantPairing` |
| `CourantAlgebroid.lean` | 8 | 0 | 0 | 0 | 0 | Structure algébroïde de Courant |
| `NarainLattice.lean` | 40 | 0 | 0 | 0 | 0 | Réseaux de Narain |
| `ActionCurvature.lean` | 6 | 0 | 0 | 0 | 0 | Courbure DFT (hors scope CHSH) |
| `K3Topology.lean` | 7 | 0 | 0 | 0 | 0 | Topologie K3 (hors scope CHSH) |
| `PhysicsDSL.lean` | 7 | 0 | 0 | 0 | 0 | DSL physique (hors scope CHSH) |
| `TDualityBuscher.lean` | 6 | 0 | 0 | 0 | 0 | Règles de Buscher (hors scope CHSH) |
| `TorusMoonshine.lean` | 2 | 0 | 0 | 0 | 0 | Moonshine (hors scope CHSH) |
| **TOTAL** | **173** | **0** | **0** | **0** | **0** | **100 % propre (`0 sorry` en code ; les occurrences de « sorry » étaient uniquement dans des docstrings)** |

## 2. Correspondance algébrique exacte (`DoubleFieldTheory` → `BornCHSH.lean`)

Le plongement canonique `embed : GenVec2 → BornVec` défini par `⟨x1, x2, p1, p2⟩ ↦ ⟨((x1 : ℝ), (x2 : ℝ)), ((p1 : ℝ), (p2 : ℝ))⟩` induit un morphisme exact entre les deux formalisations :

| Objet `DoubleFieldTheory` (`Int`, sans Mathlib) | Objet `BornCHSH.lean` (`ℝ`, Mathlib) | Relation exacte |
|---|---|---|
| `OddMetricInvariance.GenVec2` | `BornCHSH.BornVec` | `embed ⟨x1, x2, p1, p2⟩ = ⟨(x1, x2), (p1, p2)⟩` |
| `OddMetricInvariance.eta2 u v : Int` | `BornCHSH.eta (embed u) (embed v) : ℝ` | `(eta2 u v : ℝ) = eta (embed u) (embed v)` |
| `factorizedT1 (factorizedT2 u)` (`= act (tDual1 * tDual2) u = act eta u`) | `BornCHSH.J (embed u)` | `embed (factorizedT1 (factorizedT2 u)) = J (embed u)` |
| `ODD22Matrix.eta2_eq_dot : eta2 u v = dot u (act eta v)` | `BornCHSH.eta_eq_H_J : eta u v = H u (J v)` | Identité fondamentale commune (sur `ℤ` vs sur `ℝ`) |
| `ODD22Matrix.IsODD22 M` (`M^T * eta * M = eta`) | Invariance de `eta` | Extension immédiate aux matrices `O(2,2;ℤ)` agissant sur `BornVec` |
| `bShear b` / `bShift b` | **Nouveau pont vers P3 (`omega`)** | Voir §3 ci-dessous |

## 3. Ce qui manque à `DoubleFieldTheory` et le résultat de pont découvert

1. **Absents de `DoubleFieldTheory` (explicitement noté dans `ODD22Matrix.lean`)** :
   - Aucune métrique généralisée définie positive `H` (seulement `η` et le produit euclidien auxiliaire `dot` sur `Int`).
   - Aucune forme symplectique `ω` ni produit hermitien `H + iω`.
   - Aucune norme réelle (`ℝ`), inégalité de Tsirelson, graphe d'exclusivité $Ci_8[1,4]$, ni seuil pondéré $1/3$.
   - `ODD22Matrix.lean` ne prouve que l'inverse à gauche (`inv M * M = 1`) sur `Int` (sans Mathlib) ; l'inverse à droite `M * inv M = 1` devient trivial dès qu'on importe Mathlib (`Matrix.mul_eq_one_comm`).
2. **Résultat de pont mathématique (`B-field shear → plancher symplectique δ > 0`)** :
   - Dans `OddMetricInvariance.lean`, le cisaillement de champ $B$ `bShear b (x1, x2, p1, p2) = (x1, x2, p1 + b*x2, p2 - b*x1)` préserve `η` (`eta2_bShear_invariant`), mais **déplace la forme symplectique `ω` de `BornCHSH.lean`** :
     $$\omega(\mathrm{bShear}_b(u), \mathrm{bShear}_b(v)) = \omega(u, v) + 2 b \,(u_{x_1} v_{x_2} - u_{x_2} v_{x_1}).$$
   - Conséquence directe : une configuration purement primale/lagrangienne ($\omega = 0$) subissant un cisaillement de champ $B$ non nul ($b \neq 0$) sur deux vecteurs non colinéaires acquiert automatiquement un **plancher symplectique $\delta > 0$**, qui active le théorème P3 (`born_symplectic_floor_raises_threshold`) et relève strictement le seuil de frustration au-dessus de $w = 1/3$ (après renormalisation `H`-unitaire).

## 4. Recommandation d'intégration technique (prochaine étape)
- **Zéro blocage de version pour le pont** : `OddMetricInvariance.lean` et `RationalTDuality.lean` compilent déjà **verbatim sous Lean `4.26.0`** sans Mathlib.
- Créer un module pont `BornDFTBridge.lean` dans `SocrateAI-Lean-Lib` (ou `experiments/EPR_born_chsh/lean/`) dès l'unification de toolchain (`v4.26.0` ou `v4.32.2`) prouvant :
  1. `embed_eta : (eta2 u v : ℝ) = eta (embed u) (embed v)` ;
  2. `embed_T1_T2_eq_J : embed (factorizedT1 (factorizedT2 u)) = J (embed u)` ;
  3. `omega_bShear_shift : omega (embed (bShear b u)) (embed (bShear b v)) = omega (embed u) (embed v) + 2 * b * (u.x1 * v.x2 - u.x2 * v.x1)` ;
  4. Rejeu `O(2,2;ℤ)` → invariance de `bornCHSHOf` sous tout `M` tel que `IsODD22 M` et `M^T M = I` (sous-groupe compact $O(2,2;\mathbb{Z}) \cap O(4)$).
