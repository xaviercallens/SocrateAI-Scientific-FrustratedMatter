# Rapport pour Xavier — physique après l'article 1 (25 déc. 2026)

Consigne du 23 déc. suivie dans l'ordre : littérature, piste M, piste E, tri de la piste F, piste S.
Rien n'est poussé. Aucun palier posé. Aucun de ces résultats n'est encore vérifié par un second modèle.

## Littérature
- Le théorème dont dépend la piste M est confirmé par une source secondaire ; l'article d'origine de 1957 n'a pas pu être lu.
- Personne, dans ce qui a été lu, ne relie la convergence de l'inversion de Möbius aux zéros de la somme du réseau.
- Le signe de la somme alternée sur l'axe réel : pas d'énoncé trouvé. Recherche courte.
- Stabilité le long du chemin de Bain : rien de précis trouvé dans le temps imparti.

## Piste M (inversion de Möbius du sel gemme)
- M1, M2, M3 : tenues. La pente vaut 1,948 à dix millions.
- M4 : non exécutable telle qu'écrite (premier coefficient nul pour CsCl et la blende). Rien substitué.
- Lecture : si la pente converge vers 1,95, le demi-plan certifié de l'article 1 (2,24) ne serait pas optimal. Conjecture
  lue sur des flottants.

## Piste E (signe sur l'axe réel)
- E1 et E2 : tenues. La somme reste négative sur tout l'intervalle pour le sel, le CsCl et la blende, certifié par boîtes.
- Tous les contrôles passent : constantes de Madelung retrouvées, zéro planté non certifié, terme retiré détecté.
- Le premier passage a échoué : boîtes indécises tout près de trois demis. Ce n'était pas un zéro mais une perte de précision
  de l'outil à cet endroit. Méthode d'encadrement corrigée, seuils inchangés, sortie ratée conservée.
- À savoir : le témoin « signe de la deuxième couche retourné » change la valeur mais pas le signe. Le certificat de signe ne
  voit donc pas ce genre de faute ; seuls les contrôles de valeur la voient.
- Un deuxième fichier de sortie est inutilisable (deux de mes lancements ont écrit dedans en même temps) ; conservé, rejoué.

## Piste F (zéros de Fisher)
- Aucun calcul, comme demandé. Le tri des phrases est consigné.
- Trois brouillons non figés vous sont soumis dans `prereg/DRAFT_P-F1…`, `DRAFT_P-F2…`, `DRAFT_P-F3…`.
- Mon avis : abandonner F1 (déjà répondu par l'article 1) et F2 (sans objet depuis la piste E). Seul F3 a un test qui peut
  échouer ; il demande d'abord de lire une référence de 1945 que l'article 1 ne cite que par sa notice.

## Piste S (ce qui tient debout)
- S1 : tenue. S2 (le rêve) : réfutée.
- La plage où le réseau n'a aucun phonon instable est bien plus étroite que celle des pentes et change avec le potentiel :
  de 0,99 à 1,56, de 1,16 à 1,59 et de 0,94 à 1,51 selon la loi, contre 0,71 à 2 pour les pentes.
- Limites : flottants, grille finie, déformations homogènes ignorées. Rien de nouveau n'est revendiqué.

## Écarts à la consigne
- Piste M : un contrôle amendé après un échec au tour d'essai, seuil inchangé.
- Piste E : deux amendements du code après le premier échec, décrits dans le journal.
- Piste S : programme Rust écrit pour l'occasion au lieu du fichier nommé dans la consigne, qui ne couvre qu'un réseau et un
  potentiel. L'essai de S a été lancé avant que E soit rédigée, alors que la consigne demande de s'arrêter entre deux pistes.
- Cœurs 4 et 5 au lieu de 2 et 3.
- Des fichiers plus anciens du dépôt contiennent des chemins de machine ; je ne les ai pas touchés.

## Pour un article 2
Rien ne peut y entrer avant vérification (règle 4 du dépôt). Candidats, dans l'ordre de solidité :
1. le signe sur l'axe réel pour trois cristaux (piste E, certifié) ;
2. la pente de l'inversion de Möbius et la conjecture qu'elle porte (piste M, flottants) ;
3. la plage sans phonon instable le long du chemin de Bain (piste S, flottants, probablement connu).
Une vérification croisée de M et E par agy est en cours ; S n'est pas encore soumise.

## Durées
Littérature : une heure. M : deux minutes. E : une minute de calcul, une heure de mise au point. S : vingt minutes.

result: pistes M, E, S faites en local — M1 à M3, E1, E2, S1 tenues ; S2 réfutée ; M4 non exécutable ; F en attente de votre choix ; tout reste à vérifier.
