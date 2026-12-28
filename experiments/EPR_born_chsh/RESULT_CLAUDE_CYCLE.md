# RESULT — EPR, cycle frustré et seuil 1/3 (27 déc. 2026)

Producteur : Claude (Fable 5.2), hors dépôt. PREREG `PREREG_CYCLE.md` sha256 ba499a84886a0bdc…, figé avant la
recherche de littérature et avant le test P2. Flânerie : aucun lien avec les articles du programme.
Aucun palier posé ; vérificateur d'une autre famille dû.

## Verdicts

| Prédiction figée | Verdict | Détail |
|---|---|---|
| **P1** seuil exactement 1/3 pour (1,1,1,w), en toute dimension | tenue (preuve papier ; cœur algébrique vérifié par le noyau sur ℤ) | 1 − a·b = ½‖a − b‖², trois pas, identité polynomiale. Non aveugle (calcul flottant antérieur) |
| **P2** critère « résistances en série » : pas d'avantage ssi 1/w ≥ Σ 1/w_j | tenue, étage X | 1 996 jeux de poids sur le 4-cycle, 499 sur le 6-cycle : **0 exception** ; plus petit avantage prédit observé 2,2·10⁻⁷, plus grand écart là où aucun n'est prédit 9·10⁻¹⁶ ; l'optimum en dimension 4 ne dépasse jamais l'optimum plan (6,7·10⁻¹⁶) |
| **P3** pour le biais produit (p, q), frontière pq = 1/2 | tenue | la source (Lawson, Linden, Popescu, arXiv:1011.6245) donne bien p = 1/(2q) ; nos valeurs coïncident avec leur formule à 10⁻¹⁶ dans la région d'avantage |
| **P4** le fait est déjà connu | **tenue, et plus que prévu** | la même source donne le critère pour une distribution quelconque sur quatre entrées : 1/P₀₀ + 1/P₀₁ + 1/P₁₀ − 1/P₁₁ ≤ 0. C'est notre critère du 4-cycle. **Rien de nouveau pour CHSH.** |

Témoin positif : poids égaux → 2,8284271 (n = 2) et 5,1961524 (n = 3), conformes. Témoin négatif : sans frustration,
des signes tous égaux atteignent la somme des poids (exact).

## Lean 4

**Compilé ici** (`lean/FrustratedCycle.lean`, Lean 4.26.0 sans Mathlib, sha256 9089da3bd401c172…) : 9 théorèmes,
0 `sorry`, axiomes `propext`, `Classical.choice`, `Quot.sound` au plus.

- `frustrated` : aucun choix de signes ne satisfait trois accords et un désaccord.
- `signs_le`, `signs_attained`, `chsh_le_two` : la valeur « signes » vaut (somme des poids) − 2·(plus petit poids).
- `three_step_identity`, `three_step_scalar`, `three_step_vector` : le certificat des trois pas, pour des vecteurs
  **entiers** de dimension quelconque.
- `one_third`, `one_third_sharp` : le seuil 1/3 pour ce lemme, et son exactitude.

Mutants passés au noyau : seuil 1/2, borne à 3m, positivité retirée, condition de résistance retirée, frustration
levée — **5 tués sur 5** ; le fichier inchangé passe.

**Une faute attrapée par le noyau** : ma première version de `signs_le` oubliait que les poids doivent être
positifs. L'énoncé était faux ; Lean a rendu un contre-exemple. Corrigé, et noté dans le fichier.

**Non compilé** (`lean/FrustratedCycleReal.lean`) : l'énoncé sur des vecteurs unité réels, qui est le vrai théorème
(`vectors_le_signs`, `one_third_real`). Il demande Mathlib, dont le cache n'est pas accessible d'ici. Ce fichier
n'est **pas une preuve** tant qu'il n'a pas compilé chez toi.

## Limites

- La partie compilée ne parle que de signes et de vecteurs entiers : elle ne contient pas la borne de Tsirelson.
  Mathlib a déjà CHSH et Tsirelson pour le cas non pondéré (`Mathlib/Algebra/Star/CHSH.lean`).
- La nécessité du critère (avantage dès que 1/w < Σ 1/w_j) n'est ni prouvée ni formalisée : calcul au second
  ordre sur papier, plus le test flottant.
- Le cas des cycles à 2n liens n'a pas été cherché dans la littérature ; il est très probablement connu.
- Sources lues par extraits et résumés automatiques.
- Première version du test P2 (boucles Python) arrêtée après dix minutes sans résultat : trop lente. Réécrite
  en vectorisé, 13 secondes. Rien n'avait été lu de la première.
