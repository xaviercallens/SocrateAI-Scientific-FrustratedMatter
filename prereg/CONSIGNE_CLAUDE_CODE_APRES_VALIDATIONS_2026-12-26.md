# Consigne pour Claude Code — après les validations D1, C4 et la relecture croisée (26 déc. 2026, soir)

Rédigée avec l'assistance d'une IA (Claude, Anthropic). Elle complète, sans les remplacer, les consignes
`CONSIGNE_CLAUDE_CODE_SUITE_PISTE_B_2026-12-26.md` et `CONSIGNE_CLAUDE_CODE_PISTES_C_D_H_2026-12-26.md`.
Dépôt : FrustratedMatter, branche `agora/claude/physique-apres-article1`, tête `f6e44d8`.

## Règles inchangées
Rien n'est poussé sans Xavier. Aucun contact extérieur. Identité de commit noreply. Aucun palier posé par une IA ;
le producteur n'est jamais le vérificateur. Un PREREG figé ne se modifie pas : addenda datés seulement. Les
prédictions manquées et les sorties ratées se conservent. Les nombres d'un RESULT se copient d'un fichier de sortie.
Calcul lourd sur les cœurs 4 et 5, un job à la fois ; boucles chaudes en Rust.

## Ce qui est fait (ne pas refaire)
- D1, témoin exact (`experiments/D_exact_control/`) : certificat correct (2,379442 sous la frontière exacte
  2,38228611 ; aucun zéro à +0,01). L'optimiseur flottant s'arrête 3,2e-3 (N = 1e4) puis 8,4e-4 (N = 1e5) trop bas :
  trois prédictions manquées. Non relu par l'autre famille.
- C4, sources d'origine (`docs/LITERATURE.md`) : lues par un sous-agent. Aucun lien publié entre convergence de
  l'inversion de réseau et zéros d'une somme de réseau. Antériorité de principe : Bombieri–Mueller 2008 (formes à deux
  variables), connue de seconde main seulement.
- Relecture croisée des pistes C et H (`experiments/H_first_zero_height/verify_agy/`) : certificat du cubique simple
  et formule de densité confirmés ; quatre corrections appliquées.

## Conséquences à respecter dans tout texte
1. Les optima flottants (1,9422 sel gemme ; 1,8918 cubique simple) sont des **estimations par défaut**, jamais « la
   frontière ». Seuls les encadrements certifiés s'énoncent comme résultats.
2. Borne haute du cubique simple : 2,28952 (et m >= 4,57904), pas 2,2895.
3. Hauteurs : H(1,75) = 10^2,33 ; H(1,80) = 10^3,09. Au-delà de 1,85 les hauteurs ne reposent que sur l'échantillonneur
   du producteur : écrire « attendu », jamais « hors de portée » sans réserve.
4. Aucune revendication de nouveauté tant que Bombieri–Mueller 2008 n'est pas lu.

## Tâches, dans l'ordre
- V1. Lire Bombieri–Mueller, Forum Math. 20 (2008) 359 (texte à fournir par Xavier si l'accès échoue). Dire ce qu'ils
  calculent, par quelle équation, avec quelles valeurs. Mettre à jour `docs/LITERATURE.md`. Tant que V1 n'est pas
  fait, l'article autonome sur la piste B ne se rédige pas.
- V2. Optimiseur : nouveau tour pré-enregistré sur le témoin exact. Hypothèse à tester : l'arrêt précoce vient du
  nombre fixe de passes et du seuil 1e-9. Mesurer l'écart à 2,38228611 en fonction du nombre de passes (x10, x100).
  Si l'écart se ferme, refaire le sel gemme et le cubique simple avec le réglage validé, sous un nouveau PREREG.
- V3. Contrôles des vérificateurs de Rouché (`rouche_check.py`, `rouche_lattice.py`, `rouche_dh.py`) : ajouter pour
  chacun le contrôle K5 (disque planté que le bord droit certifierait à tort) et fixer le nombre d'échantillons des
  exécutions plantées à partir de L. Tester avec les deux mutants du relecteur.
- V4. Piste H : mutants de l'échantillonneur (non lancés par le relecteur) ; contrôle de troncature (N = 3e4) au
  rayon 0,002 à 1,88 et 1,90 ; plus de graines à 1,55 (le total 0,0484 est 7,5 % sous la valeur de Jessen 0,0522) ;
  une méthode indépendante à 1,85 (échantillonnage d'importance).
- V5. Relecture croisée de la piste D par l'autre famille.
- Ensuite seulement : B4 à B8, C3, C5, C6, 2D, U2 des consignes précédentes.

## Arrêt
S'arrêter après chaque tâche, écrire RESULT.md et une demande de vérification, puis demander à Xavier avant de pousser.
