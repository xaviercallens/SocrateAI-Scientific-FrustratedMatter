# Consigne Claude Code — physique après l'article 1 : quatre pistes, seuils figés

Dépôt : xaviercallens/SocrateAI-Scientific-FrustratedMatter (physique). Source des résultats : SocrateAI-Scientific-FrustratedOptimality, article paper/article_charged_lattice_zeros.tex. Écrit le 23 décembre 2026, 15 h 05, **avant tout calcul**, par Claude (session de conversation) à la demande de Xavier. Les seuils ci-dessous sont figés : les copier mot pour mot dans prereg/, calculer leur sha256, committer, **puis seulement** lancer quoi que ce soit.

## 0. Règles

  - AGENTS.md du dépôt s'applique (pré-enregistrement, vérification indépendante, paliers). Un palier n'est jamais accordé par une IA.
  - **Littérature d'abord, bloquante** (§1). Si un énoncé est déjà connu, le tour devient une contre-vérification et on l'écrit.
  - Boucles de plus de 20 secondes en Rust. Flottant = palier X ; Arb ou exact = palier B proposé.
  - Tous les contrôles tournent, y compris au tour d'essai. Échecs consignés sous le texte d'origine, sans réajuster.
  - Rien n'est poussé sans Xavier. Aucun contact extérieur. Identité de commit noreply.
  - **Ne pas lancer la piste P3 (température finie)** : le gain du m.c.c. vaut au plus 4,0e-20 A1 (tableau P6-7), soit environ 5e-16 K pour A1 = 1 eV (P6-8).
  - Ordre : §1, puis M, puis E, puis F, puis S. S'arrêter après chaque piste et écrire RESULT.md + demande de vérification.

## Rappels chiffrés de l'article 1 (à relire dans le .tex avant usage)

Z_X(s) = Σ_{x≠0} q(x)|x|^(−2s) = Σ_n c_n n^(−s), n = |x|², convergence absolue pour Re s > 3/2. Sel gemme : c_n = (−1)^n r_3(n), c_1 = −6. Demi-plan sans zéro certifié : Re s ≥ 2,24. Zéro certifié : 1,75209738616538 + 9,41645709877172 i. CsCl : demi-plan 2,310 ; zéro à Re = 1,8549. Blende : demi-plan 2,200 ; zéro à Re = 1,7617.

## 1. Littérature (bloquante, une demi-journée au plus)

Livrer docs/LITERATURE_2026-12-23.md, une ligne par référence : lu en entier / résumé seul / non trouvé, et ce qu'elle établit.

1.  **Inversion de Möbius sur réseau** : N.-X. Chen (1990, « Modified Möbius inverse formula and its applications in physics », Phys. Rev. Lett.) et la suite (potentiels par inversion de réseau, y compris cristaux ioniques). Question : quelqu'un a-t-il relié la convergence de l'inversion aux zéros de la série de Dirichlet du réseau ?
2.  **Théorème de Hewitt–Williamson** (1957) ou équivalent (Wiener–Lévy pour les séries de Dirichlet) : énoncé exact. Ma lecture de mémoire, **à vérifier** : l'inverse d'une série de Dirichlet absolument convergente pour Re s ≥ σ l'est aussi si et seulement si |Z| est minoré par une constante positive sur ce demi-plan.
3.  **Signe des constantes de Madelung généralisées** pour les lois en puissance (Borwein, Glasser, McPhedran, Wan, Zucker, *Lattice Sums Then and Now*, déjà cité [BGMWZ13]) : la somme alternée du sel sur l'axe réel change-t-elle de signe ? Résultat connu ?
4.  **Zéros de Fisher / Lee–Yang** pour des fonctions de partition à énergies log n (gaz de primons, Julia, Spector, Bost–Connes) : chaque phrase de docs/FISHER_ZEROS.md reçoit « gardée (référence) », « reformulée » ou « supprimée ».
5.  **Stabilité de Born le long du chemin de Bain** pour potentiels de paire (Milstein et suite) : plages de stabilité mécanique connues pour r^(−n), Lennard-Jones, Gauss. Si le point 2 est faux ou plus faible que ma lecture, réécrire les prédictions M avant de les figer, et le dire.

## 2. Piste M — l'inversion de Möbius et les zéros (prioritaire)

Définition. b = inverse de Dirichlet de c : b_1 = 1/c_1, Σ_{d|n} c_d b_{n/d} = 0 pour n > 1. A(N) = Σ_{n≤N} |b_n|. Pente locale p(N) = log(A(N)/A(N/10)) / log 10. Calcul : Rust, N = 10^7, flottant double avec sommation compensée ; contrôle exact en rationnels pour n ≤ 2 000 (écart relatif < 1e-10, sinon arrêt). **Prédictions figées (sel gemme) :**

  - **M1.** p(10^7) ∈ [1,70 ; 2,24]. Réfutée si p(10^7) > 2,24 (contredirait le demi-plan certifié via le théorème du §1.2 : alors chercher d'abord l'erreur chez nous) ou si p(10^7) < 1,70.
  - **M2 (témoin positif).** En s = 2,5 : |Z(2,5) · Σ_{n≤10^6} b_n n^(−2,5) − 1| < 1e-3.
  - **M3 (témoin négatif).** En s = 1,6 : les produits partiels Z(1,6) · Σ_{n≤N} b_n n^(−1,6) pour N = 10^5, 10^6, 10^7 diffèrent entre eux de plus de 0,1.
  - **M4 (les trois cristaux).** L'ordre des pentes p(10^7) suit l'ordre des demi-plans certifiés : blende ≤ sel ≤ CsCl. Réfutée si l'ordre est autre avec un écart supérieur à 0,02.
  - Estimation grossière avant prédiction : le zéro certifié impose une abscisse d'au moins 1,752 ; le demi-plan, au plus 2,24 ; la pente locale converge lentement et par en dessous, d'où la borne basse à 1,70. **Relevé sans prédiction :** le plus grand Re ρ des zéros de Z_NaCl pour 0 ≤ t ≤ 200, avec le certificateur de l'article ; le comparer à p(N). **Lecture physique (palier C au mieux, à écrire avec sa fenêtre) :** l'inversion de Möbius d'une somme signée par les charges converge absolument pour une queue en r^(−m) si m ≥ 4,48 (sel), et ne le peut pas si m ≤ 3,50. Entre les deux, indécis. Pour une queue exponentielle (Born–Mayer), elle converge toujours : le dire, c'est une limite de la portée. **Kill :** si la littérature (§1.1) contient déjà ce lien avec ces nombres, la piste devient une note d'une page.

## 3. Piste E — le signe sur l'axe réel

Énoncé visé : Z_NaCl(σ) < 0 pour tout réel σ ∈ ]1/2 ; 2,24], par prolongement analytique (représentation thêta de l'article), certifié en Arb par boîtes.

  - **E1.** Aucun zéro réel sur [0,55 ; 2,24] pour le sel. **E2.** De même pour CsCl sur [0,55 ; 2,310] et la blende sur [0,55 ; 2,200].
  - Témoin positif : Z_NaCl(1/2) redonne la constante de Madelung −1,7475645946… à 1e-9. Témoin négatif : une série à signes modifiés (c_2 → −c_2) doit donner un résultat différent ; l'outil ne doit pas certifier « négatif » sur une fonction test qui s'annule (planter un zéro connu).
  - Réfutée par un zéro réel certifié. Non concluante si une boîte reste indécise après raffinement à 1e-6.
  - Lecture : la somme alternée garde le signe de la première couche pour toute loi en r^(−2σ), 2σ > 1,1. Probablement connu (§1.3) : alors contre-vérification, palier L + B.

## 4. Piste F — zéros de Fisher

Aucun calcul avant le tri du §1.4. Ensuite seulement, pré-enregistrer P-F1 à P-F3 de TODO.md dans des fichiers séparés, avec leurs propres seuils, soumis à Xavier.

## 5. Piste S — « ce qui tient debout » : pentes contre phonons (flânerie, palier R)

Question : le long de la famille tétragonale centrée de covolume 1, la plage de r où la matrice dynamique est définie positive sur toute la zone de Brillouin coïncide-t-elle avec la zone semi-stable au sens des pentes, [1/√2 ; 2] ? Trois potentiels : r^(−6), r^(−12), Gauss e^(−πr²). Code : from_FO/phonon.py, balayage r ∈ [0,6 ; 2,2] au pas 0,01, 4 096 vecteurs d'onde, flottant (palier X). On ignore les forces de déformation homogène : seule la positivité de D(q) est testée ; l'écrire.

  - **S1 (prédiction de Claude : pas de coïncidence).** Les bornes de la plage stable dépendent du potentiel : l'écart entre les trois bornes basses, ou entre les trois bornes hautes, dépasse 5 %.
  - **S2 (le rêve, à réfuter).** Pour les trois potentiels, les deux bornes sont à moins de 1 % de 1/√2 et de 2. Si S2 tient, **ne rien conclure** : refaire en Arb sur un potentiel, puis littérature.
  - Non concluante si la plage stable est vide ou non connexe pour un potentiel.

## 6. Hygiène du dépôt (sans calcul)

  - README.md : ajouter, dans « What is open », une phrase sur l'ordre de grandeur : gain maximal 4,0e-20 A1 (P6-7), donc aucune conséquence mesurable connue ; le résultat m.c.c. est un énoncé de géométrie des réseaux.
  - TODO.md : retirer « not pushed yet » (le dépôt est public) ; dater.
  - PROGRAMME.md : marquer P3 « suspendue (ordre de grandeur) », sans effacer.

## 7. Livrables

Par piste : prereg/<piste>.md (texte de cette consigne, sha256), experiments/<piste>/ (code, sorties, RESULT.md avec paliers **proposés**, VERIFY.md vide pour le vérificateur), commandes de reproduction. RAPPORT.md pour Xavier : par prédiction, tenue / réfutée / non concluante, durées, écarts à la consigne, et ce que la littérature a changé.
