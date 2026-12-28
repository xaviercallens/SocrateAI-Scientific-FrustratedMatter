# PREREG — Géométrie de Born, forme symplectique ω et extensions Lean 4 (EPR Double Échelle)

## 1. Bloc figé original (`PREREG_BORN_OMEGA.md`, 27 déc. 2026, 22h20 CET)

Figé avant toute dérivation analytique ou recherche bibliographique sur $\Phi \in (0, \pi)$ et $\delta > 0$.

- **Fonctionnelle figée** : pour des vecteurs $H$-unitaires dans $V = \mathbb{R}^d \times \mathbb{R}^d \cong \mathbb{C}^d$ muni du produit hermitien $h(u, v) = H(u, v) + i\,\omega(u, v)$, des poids positifs $(w_1, w_2, w_3, w_4) > 0$ et une holonomie symplectique $\Phi \in [0, \pi]$ :
  $$S_w(\Phi) = \operatorname{Re}\bigl(w_1 h(u_0, Jv_0) + w_2 h(u_0, Jv_1) + w_3 h(u_1, Jv_0) + w_4 e^{i\Phi} h(u_1, Jv_1)\bigr)$$
  comparée sur trois régimes : $C$ (signes $\pm 1$, $\omega = 0$), $U1$ ($d = 1$, $S^1$) et $B$ ($d \ge 2$, avec ou sans plancher $|\omega(u_i, Jv_j)| \ge \delta$).
- **Prédictions figées** :
  - **P1** : existence d'une frontière de disparition de l'avantage pour $\Phi \in (0, \pi)$. *(Verdict : réfutée — falsification féconde, le seuil $1/3$ est singulier en $\Phi = \pi$.)*
  - **P2** : effondrement dimensionnel $S_w^B(\Phi) = S_w^{U1}(\Phi)$ pour tout $d \ge 1$. *(Verdict : tenue, preuve papier `[C]`.)*
  - **P3** : relèvement strict du seuil au-dessus de $w = 1/3$ sous plancher symplectique $\delta > 0$ en $\Phi = \pi$. *(Verdict : tenue, formalisée en Lean 4 `BornCHSH.lean` Partie 5–6 : $S_{(1,1,1,1/3)} \le 8/3 - \delta^4/6$.)*
  - **P4** : frontière des $2n$-cycles pilotée par $R_{\text{eq}} = \sum 1/w_j$. *(Verdict : révisée — spécifique à $\Phi = \pi$.)*
  - **P5** : hypothèse nulle de nouveauté ($U1$ déjà connu comme anneau XY / jonctions Josephson avec flux $\Phi$). *(Verdict : confirmée dans `docs/LITERATURE_2026-12-28_born_chsh_epr.md`.)*
- **Cinq témoins figés** : Positif 1 ($\Phi=\pi$, poids 1 → $2\sqrt{2}$), Positif 2 ($\Phi=\pi$, $(1,1,1,w)$ → seuil $1/3$), Négatif 1 ($\Phi=0$ → $\sum w_j$), Négatif 2 ($\delta=1$ → $0$), Négatif 3 ($w_4=0$ → $w_1+w_2+w_3$).

## 2. Amendement daté (28 déc. 2026, 07h45 UTC) — Formalisation Lean 4 des chantiers Tier B

Auteur de l'amendement : Antigravity (Gemini), avant rédaction des Parties 7 et 8 de `BornCHSH.lean`.
- **Théorèmes visés (cibles de mécanisation Lean 4.26.0 + Mathlib `v4.26.0`)** :
  1. **Partie 7** : preuve formelle de la nécessité (et équivalence `↔`) du critère des résistances en série en $\Phi = \pi$ (`born_series_resistance_necessary`, `born_series_resistance_iff`) pour tous poids positifs $(u, v, t, w) > 0$.
  2. **Partie 8** : certification formelle complète de $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$ dans l'espace de Born (`lovasz_theta_ci8_le` pour toute représentation orthonormale et poignée unitaire + `lovasz_theta_ci8_attained` par construction explicite).
- **Critère d'échec (kill criterion)** : présence de tout `sorry`, `admit`, `native_decide`, axiome hors `{propext, Classical.choice, Quot.sound}`, ou mutant survivant au noyau Lean 4.26.0.
- **Règle d'indépendance (`AGENTS.md` règle 4)** : aucune promotion au tier `[A]` pour `BornCHSH.lean` tant qu'un vérificateur indépendant d'une autre famille (Claude Code / Hermes via AMCP + PR) n'a pas rejoué `lake build`, `#print axioms` et les tests de mutation et produit `VERIFY.md`.
- **Lien FOUNDATIONS** : piste autonome EPR/Born/CHSH (ne dépend pas des théorèmes T1–T9 sur les gaussiennes bi-échelles de `FOUNDATIONS.md`).
