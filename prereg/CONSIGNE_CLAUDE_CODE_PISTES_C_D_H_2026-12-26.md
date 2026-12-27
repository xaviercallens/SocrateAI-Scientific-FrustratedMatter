# Consigne pour Claude Code — pistes C (réseaux cubiques), D (témoin exact) et H (hauteur du premier zéro)

Rédigée le 26 décembre 2026 avec l'assistance d'une IA (Claude, Anthropic), à la demande du propriétaire du dépôt.
C'est une consigne de travail, pas un résultat. Elle ne pose aucun palier. Elle complète
`CONSIGNE_CLAUDE_CODE_SUITE_PISTE_B_2026-12-26.md`, dont les règles (section 3) s'appliquent ici sans changement.

## 0. À lire d'abord
1. `AGENTS.md`, `CLAUDE.md`.
2. `experiments/B_bohr_frontier/RESULT.md` et `verify_agy/README.md` (méthode et contrôles).
3. `experiments/C_cubic_frontier/RESULT.md` et `LOG.md` (premier tour, non relu).
4. `prereg/C_cubic_frontier.md` (figé : ne pas le modifier).

## 1. État de départ
- Sel gemme : 1,9369 < sigma* <= 1,966875 (relu jusqu'à 1,97625).
- Cubique simple : zéros de partie réelle > 1,8618 (certifié, non relu) ; borne haute triviale 2,2895 ; flottant 1,892.
- Cubique à faces centrées : rien de certifié ; flottant 1,689 non stabilisé ; le certificat a échoué (queue trop lourde).
- Littérature : aucune valeur trouvée pour les réseaux cubiques, aucun critère de convergence pour l'inversion de
  réseau de Chen ; textes d'origine de Chen (PRL 64, 1193 ; livre de 2010) et Ninham et al. (Physica A 186, 441) non lus.

## 2. Travaux, par ordre de priorité
Un PREREG figé (sha256) par travail, avant tout calcul ; LOG, RESULT, demande de vérification ; s'arrêter après chacun.

**D1 — témoin exact (à faire en premier, peu coûteux).** Faire tourner l'optimiseur et le certificat de Rouché sur la
deuxième fonction de Davenport–Heilbronn, dont Bombieri et Ghosh (2011) donnent la borne supérieure exacte des parties
réelles des zéros : 2,3822861089. Lire d'abord leur définition exacte dans le texte (ne pas se fier à cette consigne
pour les coefficients). Prédiction à figer : écart entre l'optimum flottant et la valeur exacte, en fonction de N.
Si la méthode ne retrouve pas ce nombre, le dire, et revoir ce que valent les optimums des pistes B et C.

**C3 — relecture du premier tour de C.** Vérification croisée par une autre famille de modèles de `rouche_lattice.py`
(formule de queue pour fcc : cellules de volume 2, rayon de recouvrement 1 ; signes), du certificat du cubique simple, et
de la lecture « convergence de l'inversion ».

**C4 — littérature primaire.** Lire Chen (1990), le chapitre du livre sur l'inversion de réseau, et Ninham et al.
(1992). Écrire dans `docs/LITERATURE.md` ce qui y est dit de la convergence. La nouveauté n'est annoncée qu'après.

**C5 — borne haute pour le cubique simple.** Adapter la borne groupée de la piste B (le signe du sel gemme est codé en
dur dans les modes `g3`, `g3cert`, `gs` et dans `g3_prepare.py` : le paramétrer par réseau, avec témoin de non-régression
sur le sel gemme). Question visée : l'exposant 4 (s = 2) est-il du côté convergent ? Estimation flottante avant de figer.

**C6 — fcc : une autre idée pour la queue.** La troncature à N laisse une queue en N^(1,5 − sigma). Pistes : N beaucoup
plus grand en Rust avec arithmétique d'intervalles ; ou chercher une série équivalente où seuls les petits premiers sont
tournés, la queue non tournée étant alors calculable par la série thêta. Rien n'est garanti ; un échec se consigne.

**H1 — à quelle hauteur est le premier zéro proche de la frontière ?** Densité des zéros selon sigma par la fonction de
Jessen (moyenne de log|Z_chi| sur le tore), d'abord là où un recensement existe (zéros du sel gemme jusqu'à la hauteur 200,
article 1) comme témoin positif, puis extrapolation vers 1,9. Précédent de méthode à lire : arXiv:2609.04993. Flottant,
palier X ; dire clairement que l'extrapolation n'est pas une preuve.

**2D — pont vers le réseau triangulaire.** Même étude en dimension 2 (nid d'abeilles chargé, réseau carré alterné comme
témoin : il a un produit eulérien, donc aucune surprise attendue). Seulement après D1 et C3.

## 3. Ce qui n'est pas demandé
Pas de dépôt Zenodo, pas de soumission, pas de contact avec des tiers (auteurs cités compris), pas de palier, pas de
lien avec l'hypothèse de Riemann. Pas d'affirmation sur des matériaux réels.
