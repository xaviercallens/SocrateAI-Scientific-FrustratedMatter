# SocrateAI-Scientific-FrustratedMatter

Volet physique du programme « optimisation frustrée ». Carnet de recherche ouvert, en cours, **non relu par des pairs**.

Le dépôt mathématique est [SocrateAI-Scientific-FrustratedOptimality](https://github.com/xaviercallens/SocrateAI-Scientific-FrustratedOptimality)
(DOI de la version utilisée ici : [10.5281/zenodo.25251979](https://doi.org/10.5281/zenodo.25251979), v3.5.0).

## L'idée en trois lignes
Aux grandes échelles, l'énergie d'un réseau soumis à un potentiel gaussien à deux échelles devient un problème de géométrie :
écarter à la fois les voisins du réseau et ceux de son dual. Le meilleur compromis est le réseau m.c.c. (tétragonal centré,
c/a = 2^{1/4}), entre FCC et BCC. Ce dépôt part des **théorèmes démontrés** et des **conjectures restantes**, puis
remonte vers la physique : matière molle, transitions de structure, principes de dualité.

## Méthode, dans cet ordre
1. **Mathématiques d'abord** : [FOUNDATIONS.md](FOUNDATIONS.md) liste ce qui est démontré (avec son niveau de preuve) et ce
   qui reste ouvert. Aucune affirmation physique ne s'appuie sur un énoncé sans y renvoyer.
2. **Le pont** : [docs/DICTIONARY.md](docs/DICTIONARY.md) traduit tout potentiel répulsif à deux gaussiennes dans la famille
   mathématique (a, u) à une densité précise.
3. **La physique** : [PROGRAMME.md](PROGRAMME.md) liste les pistes P0-P7, chacune avec son hypothèse, les théorèmes qu'elle
   utilise, son test, sa mesure et son critère d'arrêt.

## Règles
Voir [AGENTS.md](AGENTS.md) : préinscription avant tout calcul, producteur différent du vérificateur, niveaux de preuve
explicites, aucune revendication de nouveauté sans revue de littérature.
