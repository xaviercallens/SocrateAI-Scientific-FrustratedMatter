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

## 2. Piste M — l'inversion de Möbius et les zéros (prioritaire)

Définition. b = inverse de Dirichlet de c : b_1 = 1/c_1, Σ_{d|n} c_d b_{n/d} = 0 pour n > 1. A(N) = Σ_{n≤N} |b_n|. Pente locale p(N) = log(A(N)/A(N/10)) / log 10. Calcul : Rust, N = 10^7, flottant double avec sommation compensée ; contrôle exact en rationnels pour n ≤ 2 000 (écart relatif < 1e-10, sinon arrêt). **Prédictions figées (sel gemme) :**

  - **M1.** p(10^7) ∈ [1,70 ; 2,24]. Réfutée si p(10^7) > 2,24 (contredirait le demi-plan certifié via le théorème du §1.2 : alors chercher d'abord l'erreur chez nous) ou si p(10^7) < 1,70.
  - **M2 (témoin positif).** En s = 2,5 : |Z(2,5) · Σ_{n≤10^6} b_n n^(−2,5) − 1| < 1e-3.
  - **M3 (témoin négatif).** En s = 1,6 : les produits partiels Z(1,6) · Σ_{n≤N} b_n n^(−1,6) pour N = 10^5, 10^6, 10^7 diffèrent entre eux de plus de 0,1.
  - **M4 (les trois cristaux).** L'ordre des pentes p(10^7) suit l'ordre des demi-plans certifiés : blende ≤ sel ≤ CsCl. Réfutée si l'ordre est autre avec un écart supérieur à 0,02.
  - Estimation grossière avant prédiction : le zéro certifié impose une abscisse d'au moins 1,752 ; le demi-plan, au plus 2,24 ; la pente locale converge lentement et par en dessous, d'où la borne basse à 1,70. **Relevé sans prédiction :** le plus grand Re ρ des zéros de Z_NaCl pour 0 ≤ t ≤ 200, avec le certificateur de l'article ; le comparer à p(N). **Lecture physique (palier C au mieux, à écrire avec sa fenêtre) :** l'inversion de Möbius d'une somme signée par les charges converge absolument pour une queue en r^(−m) si m ≥ 4,48 (sel), et ne le peut pas si m ≤ 3,50. Entre les deux, indécis. Pour une queue exponentielle (Born–Mayer), elle converge toujours : le dire, c'est une limite de la portée. **Kill :** si la littérature (§1.1) contient déjà ce lien avec ces nombres, la piste devient une note d'une page.

