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

## 3. Piste E — le signe sur l'axe réel

Énoncé visé : Z_NaCl(σ) < 0 pour tout réel σ ∈ ]1/2 ; 2,24], par prolongement analytique (représentation thêta de l'article), certifié en Arb par boîtes.

  - **E1.** Aucun zéro réel sur [0,55 ; 2,24] pour le sel. **E2.** De même pour CsCl sur [0,55 ; 2,310] et la blende sur [0,55 ; 2,200].
  - Témoin positif : Z_NaCl(1/2) redonne la constante de Madelung −1,7475645946… à 1e-9. Témoin négatif : une série à signes modifiés (c_2 → −c_2) doit donner un résultat différent ; l'outil ne doit pas certifier « négatif » sur une fonction test qui s'annule (planter un zéro connu).
  - Réfutée par un zéro réel certifié. Non concluante si une boîte reste indécise après raffinement à 1e-6.
  - Lecture : la somme alternée garde le signe de la première couche pour toute loi en r^(−2σ), 2σ > 1,1. Probablement connu (§1.3) : alors contre-vérification, palier L + B.

