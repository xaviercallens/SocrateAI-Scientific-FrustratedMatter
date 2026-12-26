# Consigne pour Claude Code — suite de la piste B (frontière des zéros du sel gemme) et de la piste U

Rédigée le 26 décembre 2026 avec l'assistance d'une IA (Claude, Anthropic), à la demande du propriétaire du dépôt.
Ce texte est une consigne de travail, pas un résultat. Il ne pose aucun palier.

## 0. À lire d'abord, dans cet ordre
1. `AGENTS.md` et `CLAUDE.md` du dépôt (toutes les règles y sont).
2. `experiments/B_bohr_frontier/RESULT.md`, puis `LOG.md`, puis `verify_agy/README.md` et `verify_agy/REPORT.md`.
3. `prereg/B_bohr_frontier.md` (figé : ne pas le modifier).
4. `experiments/U_unequal_sharing/RESULT.md`.

## 1. État de départ
- Somme du sel gemme Z(s) = somme des (-1)^n r_3(n) n^(-s). sigma* = borne supérieure des parties réelles des zéros.
- Acquis : 1,9369 < sigma* <= 1,966875. La borne basse est en arithmétique de boules (Rouché + théorème d'équivalence
  de Bohr). La borne haute est un découpage en boîtes du tore des phases de 2, 3, 5, en double précision avec tolérance
  d'arrondi écrite. Relu par une autre famille de modèles : 1,9369 et 1,97625 seulement.
- Recherche flottante : 1,93986 ; 1,94141 ; 1,94194 ; 1,94216 pour N = 1e4 à 1e7, un seul bassin. Pente de Möbius de la
  piste M : 1,9484. On ne sait pas laquelle est la bonne.

## 2. Travaux demandés, par ordre de priorité
Chaque travail a son propre PREREG figé (sha256) avant tout calcul, son LOG, son RESULT et une demande de vérification.
S'arrêter après chaque travail.

**B4 — faire relire ce qui ne l'a pas été.** Vérification croisée (autre famille de modèles, copie isolée, sans commit)
des cinq bandes à N = 1e6 entre 1,966875 et 1,97625, du cercle final à N = 1e6, de la version 2 des contrôles, et de la
lecture du théorème de Hewitt–Williamson (lire la source primaire, pas une source secondaire).

**B5 — rendre la borne haute entièrement certifiée.** Refaire l'évaluation des boîtes en arithmétique d'intervalles
(Rust avec arrondis dirigés, ou Arb) pour retirer l'étoile du palier proposé. Témoin : retrouver les mêmes bandes.
Témoin négatif : une bande à cheval sur le zéro certifié doit être refusée.

**B6 — resserrer la borne haute.** Faire entrer les phases de 7, 11, 13 dans le découpage (six dimensions). L'estimation
flottante `out/gs_float.txt` donne une marge de +0,18 contre +0,07 à 1,98, soit un gain attendu d'environ 0,01. Estimer le
coût avant de lancer ; boucle chaude en Rust ; point de reprise ; prédiction figée après l'estimation grossière.

**B7 — resserrer la borne basse et lever le doute du bassin.** (a) Les 200 départs promis par le PREREG et non faits :
les faire à N = 1e5 avec des graines indépendantes, et dire si un bassin dépasse 1,9425. (b) Certificat de Rouché avec
les phases à N = 1e7 (fichier non versionné, à régénérer par `bohr refine`). (c) Dire honnêtement si la suite converge
vers 1,942 ou vers 1,948 ; si un départ atteint 1,948, c'est un résultat ; sinon, l'écrire comme tel.

**B8 — les deux autres cristaux.** Même encadrement pour CsCl et la blende, avec les demi-plans de l'article 1 comme
point de départ. Vérifier d'abord que la méthode s'applique (premier coefficient nul : le théorème de Bohr reste valable,
l'inversion de Möbius non).

**U2 — suite du budget de chaînes.** Écrire la prédiction testable (fractions d'interface par particule en rapport 4:3
dans Th3P4) sous forme de note courte ; essayer les trois systèmes asymétriques du supplément de la prépublication ;
comparer au mécanisme de Xia et al. (2022). Ne rien affirmer sur le mécanisme réel.

**Article.** Seulement après B4 : un article court et autonome sur l'encadrement de sigma*, en anglais, avec la section
« ce qui n'est pas montré ». Préparer le .tex, le .pdf et la fiche Zenodo ; ne rien déposer.

## 3. Règles (rappel ; le détail est dans AGENTS.md)
- Aucune promotion de palier par une IA. Le producteur n'est jamais le vérificateur. Les paliers sont posés par le
  propriétaire.
- Rien n'est poussé, déposé, soumis ni envoyé à un tiers sans demande explicite du propriétaire, à chaque fois.
- Ne jamais modifier un PREREG ni un addendum. Une prédiction manquée reste écrite comme manquée. Les sorties ratées et les
  contrôles échoués sont conservés et journalisés.
- Pas de nouveauté annoncée sans recherche de littérature consignée dans `docs/LITERATURE.md`, avec ce qui a été lu en
  entier et ce qui ne l'a pas été.
- Aucun lien avec l'hypothèse de Riemann n'est fait ni suggéré.
- Tous les contrôles tournent à chaque tour, y compris des versions volontairement fausses des programmes : un contrôle
  qui laisse passer une version fausse est un défaut à corriger avant de conclure.
- Les nombres écrits dans un RESULT sont copiés d'un fichier de sortie, jamais tapés de mémoire.
- Boucles de plus de vingt secondes en Rust ; un seul calcul lourd à la fois ; calculs longs détachés avec point de reprise.
- Déclarer l'assistance IA dans chaque fichier produit. Pas de chemins de machine ni de données personnelles dans le dépôt.
- Identité de commit sans adresse personnelle ; message terminé par « no tier promoted ».
