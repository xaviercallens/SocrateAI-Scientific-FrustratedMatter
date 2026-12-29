# PREREG — cycle frustré pondéré : quand les vecteurs ne font pas mieux que les signes (27 déc. 2026)

Producteur : Claude (Fable 5.2). Flânerie EPR, palier R au départ. Figé avant la recherche de littérature et
avant tout nouveau calcul. Aucun lien avec les articles du programme.

**Objet.** Cycle à 2n liens, poids w_j > 0, parité frustrée (un nombre impair de liens « contraires », ramené par
changement de jauge à un seul, placé sur le lien le plus faible, de poids w). Valeur « signes » : max sur des ±1.
Valeur « vecteurs » : même somme, signes remplacés par des vecteurs unité (relaxation ; pour n = 2 c'est la borne
de Tsirelson du jeu CHSH pondéré).

**Déjà vu (non aveugle).** Pour les poids (1,1,1,w) : égalité des deux valeurs pour w ≤ 1/3, avantage des vecteurs
au-delà (calcul flottant du 27 déc., `RESULT_chsh_twist.json`).

**Prédictions figées.**
- **P1.** Pour (1,1,1,w), le seuil est exactement 1/3, et pour w ≤ 1/3 la valeur vecteurs vaut 3 − w en toute
  dimension. Preuve attendue : identité 1 − a·b = ½|a − b|², inégalité triangulaire sur trois pas, puis
  (x+y+z)² ≤ 3(x²+y²+z²).
- **P2 (nouvelle, non calculée).** Critère général « résistances en série » : les vecteurs ne font pas mieux que les
  signes **si et seulement si** 1/w ≥ Σ_{j ≠ faible} 1/w_j. Test : 2 000 jeux de poids tirés au hasard sur le
  4-cycle et 500 sur le 6-cycle ; le signe de (1/w − Σ 1/w_j) doit prédire l'absence ou la présence d'un avantage
  (seuil numérique 10⁻⁷), sans exception hors d'une bande |1 − w·Σ1/w_j| < 10⁻³.
- **P3 (de mémoire, à confronter à la source).** Pour le jeu CHSH à entrées biaisées de probabilités p et q
  (Lawson, Linden, Popescu, vers 2010), le critère P2 donne « pas d'avantage quantique ssi pq ≥ 1/2 » ; je crois
  que c'est leur résultat. Si la source dit autre chose, P3 est fausse et P2 est suspecte.
- **P4.** Le fait est connu sous une forme ou une autre (la formulation « résistances » peut-être pas). Si la
  littérature contient déjà P2, on la cite et on s'arrête là.

**Contrôles.** Positif : poids égaux → 2n·cos(π/2n). Négatif : cycle non frustré → valeurs égales, quel que soit w.
