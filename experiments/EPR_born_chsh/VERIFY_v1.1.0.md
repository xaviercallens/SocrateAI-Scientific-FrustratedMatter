V2 v1.1.0 RÉSERVES

# Rejeu indépendant V2 de `v1.1.0-epr-born-chsh` (`7a59f56`), 2 janvier 2027

- **Producteur :** agy (Gemini).
- **Vérificateur :** Claude Code (Anthropic), sur le nœud de calcul ; autre famille de modèles.
- Aucun palier n'est promu (`H-TIER`), rien n'est publié (`H-PUB`), aucun tag n'est poussé, le papier n'est pas modifié.

**En bref.** Tout ce que le papier affirme et que j'ai pu rejouer est vrai :
- construction, axiomes, mutants, tests, Arb ;
- les corrections M1 à M5 sont appliquées.

Les réserves portent sur l'outillage de rejeu (réserves 1 et 2) et sur trois points de rédaction (réserves 3 à 5). Aucune ne remet en cause un énoncé mathématique.

## 1. Clone et empreintes

| Élément | Résultat |
|---|---|
| Clone neuf depuis GitHub, `git checkout v1.1.0-epr-born-chsh` | `git rev-parse --short=7 HEAD` = `7a59f56` |
| `paper/born_symplectic_frustration.pdf` | sha256 `cd0face34fc1fe1e470e16a1f1f4a1c4e931087bbb6d8110ffcc641728b5b227` |
| `paper/born_symplectic_frustration.tex` | sha256 `808077d9cd3f890c799459693c7c282e6af9278a7fd183404be18fe774a12b9f` |

Ces deux empreintes sont celles de ma relecture delta du 1er janvier (AMCP `amcp-d139237e6f164522`).

## 2. `tools/verify_all.sh`

- Lancé avec `LEAN_WORK_DIR`, un espace Lake déjà peuplé aux révisions épinglées, comme le script le permet. `CARGO_TARGET_DIR` est sur le disque de données.
- L'espace Lake contient exactement les 16 fichiers `.lean` du tag, vérifiés par `cmp`.

**Première exécution : échec**, exit 1. `subprocess.TimeoutExpired` après 180 s sur le mutant M02, alors que la machine était chargée par d'autres calculs sur processeur. Avant cet échec, les étapes 1 à 4 étaient passées. Le journal est gardé tel quel (réserve 2).

**Deuxième exécution, complète, machine calme : succès**, exit 0.

| Étape | Résultat |
|---|---|
| [1/6] empreintes des préinscriptions | passe |
| [2/6] porte d'hygiène Lean sans commentaires | `self_test` PASS, `gate_status` PASS |
| [3/6] pytest et démonstrations | 24 passed ; `BORN_TILTED_CHSH_DEMO_PASSED` |
| [4/6] Lean 4.26.0 + Mathlib | `Build completed successfully (7774 jobs)` |
| [5/6] banc de mutants | `ALL_LEAN_MUTANTS_KILLED (12/12, 179.4s)` ; M02 en 30,4 s |
| [6/6] vérificateur Arb 256 bits | 9 tests unitaires passés, C1 à C8 OK, `ALL_ARB_TIER_B_CHECKS_PASSED` |
| | `ALL_INDEPENDENT_V2_REPLAY_CHECKS_PASSED` |

Comme le demande la consigne, `verify_all.sh` lance bien pytest et le banc de mutants : **24 tests passent sur 24 et 12 mutants sont rejetés sur 12.**

## 3. `run_lean_mutants.py` seul

- Avec `--lean-dir` pointant sur l'espace construit : **12/12 mutants rejetés** (M01 à M12, 140,7 s), exit 0.
- **Mon propre contrôle**, avec un script qui n'est pas celui du producteur. Pour chaque mutant, le module non muté doit compiler (exit 0) et le module muté doit échouer, la première erreur tombant près de l'énoncé modifié.
  - Résultat : 12 témoins compilent, 12 mutants échouent, 12 erreurs tombent près du changement.
  - Les mutants sont donc réellement rejetés par Lean, pour la bonne raison.

## 4. `pytest -q tests/` seul

**24 passed** en 2,64 s.

## 5. Jetons interdits et axiomes

**Jetons.**
- Les 16 fichiers `.lean`, sans leurs commentaires, ne contiennent aucune occurrence de `sorry`, `axiom`, `admit`, `native_decide`, `implemented_by` ou `@[extern`.
- Les 4 occurrences de « sorry » sont toutes dans des commentaires.

**Axiomes.**
- Un fichier importe les 16 modules et applique `Lean.collectAxioms`, le mécanisme de `#print axioms`, à **toutes** les déclarations non internes de ces modules.
- Résultat : 16 modules trouvés sur 16 ; 383 déclarations, dont 269 théorèmes ; 58 déclarations sans aucun axiome ; **0 `sorryAx` ; 0 axiome non standard.** Les axiomes utilisés sont parmi `propext`, `Classical.choice` et `Quot.sound`.
- Témoin négatif de la méthode : un théorème qui utilise un axiome ajouté, puis un autre qui utilise `sorry`, sont tous deux signalés ; un théorème prouvé par `rfl` ne l'est pas.

## 6. `lake-manifest.json`

- Le manifeste est commité au tag (commit `7a59f56`), et absent de `.gitignore`.
- `verify_all.sh` le copie dans l'espace de construction avant `lake build`. Après la construction, le manifeste de cet espace est identique octet pour octet au manifeste commité : Lake ne l'a pas réécrit.
- Les 9 paquets extraits (mathlib `2df2f0150c`, plausible, LeanSearchClient, importGraph, proofwidgets, aesop, Qq, batteries `24241822ef`, Cli) sont à la révision exacte que donne le manifeste.
- Non vérifié : une construction complète depuis zéro, sans `LEAN_WORK_DIR`, avec `lake exe cache get`.

## 7. Corrections M1 à M5 du rapport V2 de `v1.0.1`

| | Demande | État |
|---|---|---|
| M1 | Corollaire SO(2) : écrire ω(u, Jv) = η(Iu, v) et présenter le « lift » comme un corollaire | **corrigée.** La relation est l'équation `eq:omega_rot`. B_ω(u,v) = B_η(Iu,v) est énoncé. Le résultat est devenu « Algebraic SO(2) Rotation Corollary », avec une remarque de portée : « elementary consequence… reusable machine-checked template rather than a deep geometric surprise ». |
| M2 | Identifications physiques au palier C | **corrigée.** Encadré (2) de la première page ; préambule de la section physique : « modeling choice carrying tier [C] » ; chaque sous-section porte [C; algebraic core proposed A, numerical X, literature L]. |
| M3 | Lignes Storz et Hensen | **corrigée.** Les deux lignes disent « no constraint (outside δ² ≤ 1) », et l'hypothèse δ² ≤ 1 est rappelée sous le tableau. |
| M4 | Citer le bon tag | **corrigée.** Le papier cite `v1.0.1-epr-born-chsh` pour mon rejeu et `v1.1.0-epr-born-chsh` pour sa version. |
| M5 | Points mineurs | **corrigée.** ZY26 est vérifiée (voir § 8). `CMP25` a maintenant ses auteurs (Hamilton, Kotschick, Pilatus). Les tailles des 16 fichiers données dans le tableau sont exactes (la plus grande : 390 lignes ; 3 942 au total). |

## 8. Littérature

**Le corollaire SO(2) est-il déjà connu ?** Je n'ai pas trouvé d'article qui l'énonce tel quel, avec Alice tournée de 90° sur le même état et les mêmes réglages de Bob. Il découle cependant en deux lignes de la borne de Tsirelson :
- B(cos θ·u + sin θ·Iu, v) = cos θ·B_η + sin θ·B_ω ≤ C pour tout θ ;
- en maximisant sur θ, on obtient B_η² + B_ω² ≤ C².

C'est ainsi que le papier le présente désormais. Les relations connues les plus proches :
- **Toner et Verstraete**, *Monogamy of Bell correlations and Tsirelson's bound*, arXiv:quant-ph/0611001 (2006).
  - Théorème 1 : ⟨B_AB⟩² + ⟨B_AC⟩² ≤ 8. C'est le même cercle de rayon 2√2, pour deux partenaires B et C d'un même Alice.
  - Théorème 5 : une violation de Bell est bornée par Q·√(1 − ⟨W⟩²), où W anticommute avec les observables du test.
- **Kurzyński, Paterek, Ramanathan, Laskowski et Kaszlikowski**, *Correlation complementarity yields Bell monogamy relations*, arXiv:1010.2012 (PRL 2011).
  - La somme des carrés des valeurs moyennes d'observables qui anticommutent est au plus 1.
  - Cela donne Tsirelson, via T_xx² + T_xy² ≤ 1, et des monogamies quadratiques.

Le corollaire ne me paraît donc pas nouveau comme énoncé de physique. Sa valeur est celle que revendique le papier : un gabarit vérifié en Lean. Voir la réserve 4.

**ZY26 (arXiv:2604.03884)**, vérifiée à la source.
- Tianrun Zhao et Nengkun Yu (Stony Brook), *Formalizing CHSH Rigidity in Lean 4*, v1 du 4 avril 2026.
- Ils formalisent la rigidité robuste de CHSH (auto-test du singulet), relèvent une lacune chez McKague, Yang et Scarani (2012), et citent `Mathlib/Algebra/Star/CHSH.lean` pour la borne de Tsirelson.
- La citation du papier (auteurs, identifiant, avril 2026, rigidité CHSH en Lean 4) est correcte. Voir la réserve 5.

## Réserves

1. **`run_lean_mutants.py` rapporte 12/12 sans rien avoir testé s'il est lancé sur un dossier non construit.**
   - Démontré : lancé sur une copie de `experiments/EPR_born_chsh/lean` du clone neuf, sans construction (c'est le dossier par défaut du script), il affiche `ALL_LEAN_MUTANTS_KILLED (12/12, 107.2s)` et sort avec le code 0.
   - Pourtant, même le module non muté échoue dans ce dossier : `error: unknown module prefix 'BornCHSH'`.
   - La raison : le banc compte comme « tué » tout mutant pour lequel Lean sort avec un code non nul.
   - À l'intérieur de `verify_all.sh`, le risque est limité, car `lake build` doit réussir avant.
   - Correctif proposé : compiler d'abord le module non muté, exiger l'exit 0, et n'accepter que les erreurs qui tombent dans le théorème visé. Mon script de contrôle, décrit au § 3, fait cela.
2. **Un délai dépassé fait échouer le rejeu.** Le délai de 180 s par mutant suffit sur une machine calme (M02 : 22 à 30 s), mais pas sous charge. Ce rejeu et celui du 1er janvier ont échoué une première fois, tous deux sur M02. `subprocess.TimeoutExpired` n'est pas intercepté et le script finit sur une trace d'erreur. Il échoue donc bien de façon fermée, mais avec un message opaque. Correctif proposé : intercepter ce cas, écrire `TIMEOUT (not killed)`, et rendre le délai réglable depuis `verify_all.sh`.
3. **Le mot « Certified » reste dans des légendes et un titre** : Figure 1(a) « Certified Born–Symplectic complementarity circle », Figure 2(a) et le titre de la section 3. Les modules `Born*` sont encore au palier « proposed A » tant que `H-TIER` n'est pas décidé. Il vaudrait mieux écrire « Lean-checked (proposed A) ».
4. **Antériorité du corollaire SO(2).** Il faudrait citer Toner et Verstraete (2006) et Kurzyński et al. (2011) comme les relations connues les plus proches, et dire que le cercle est la forme tournée d'une relation de complémentarité connue.
5. **ZY26 décrit comme « zero-marginal ».** Zhao et Yu parlent de la rigidité robuste de CHSH standard et n'emploient pas ce mot ; c'est une description des auteurs du papier. Sans conséquence.

## Non vérifié

- Une construction depuis zéro sans `LEAN_WORK_DIR`.
- Le Lemme 2.2 de Bandeira (`Ban15`) et les données de revue de `CMP25`.
- Les chiffres qui viennent d'autres dépôts (section 7 du papier).
- L'enregistrement Zenodo cité dans le README de `main` (DOI 10.5281/zenodo.25753771).
- La rigueur des preuves à la main du palier C.
- Tout ce qui relève de `H-TIER` et de `H-PUB`, qui appartiennent au propriétaire.
