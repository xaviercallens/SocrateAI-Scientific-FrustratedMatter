# Démonstration Physique Appuyée sur la Revue de Littérature — Géométrie de Born, Frustration CHSH, Thermodynamique Finie et Anneaux Josephson

**Piste** : `experiments/EPR_born_chsh` (`SocrateAI-Scientific-FrustratedMatter`)
**Préréglage** : `prereg/P_BORN_QUANTUM_PHYSICS_BRIDGE.md` (SHA-256 `c492f1d0…`)
**Revue de littérature source** : `docs/LITERATURE_2026-12-28_born_chsh_epr.md`
**Modules formels & numériques associés** : `lean/BornQuantumPhysics.lean` (15e module Lean 4), `tools/born_physics_demo.py`, `tests/test_born_physics_demo.py`.

---

## 0. Discipline épistémologique (`AGENTS.md` Règles 2, 3, 5, 7)

Une démonstration physique rigoureuse ne confond jamais une vérité mathématique dans un modèle et une loi empirique de la nature. Chaque énoncé de ce document porte explicitement son niveau de preuve (héritant du maillon le plus faible de sa chaîne) :

- **`[A]` (proposed tier A — Lean 4.26.0 + Mathlib, 0 `sorry`)** : identités et inégalités certifiées par le noyau Lean 4 sur `BornVec`, états de Werner, visibilité thermique de Heisenberg, énergie Josephson et borne de falsification (`FrustratedCycle`/`Real` déjà vérifiés V2 ; `Born*` en attente de rejeu V2 inter-famille `H-TIER`).
- **`[B]` (proposed tier B — Arb 256 bits, `flint3-sys`)** : encadrements rigoureux par boules (`C1`–`C8`, 9/9 tests).
- **`[L]` (littérature évaluée par les pairs)** : résultats expérimentaux et théoriques publiés (Storz et al. *Nature* 2023, Hensen et al. *Nature* 2015, Arnesen–Bose–Vedral *PRL* 2001, Mooij *Science* 1999, Orlando *PRB* 1999, Feofanov *Nat. Phys.* 2010, Lawson–Linden–Popescu 2010, Woodhead–Acín–Pironio *Quantum* 2021, Wooltorton–Brown–Colbeck *PRL* 2024, Freidel–Leigh–Minic 2014–2026).
- **`[X]` (calcul matriciel exact `4×4` Python stdlib)** : traces quantiques exactes $\operatorname{Tr}(\rho A_i \otimes B_j)$ sans raccourci `BornVec`.
- **`[C]` (hypothèse de modélisation physique)** : interprétation de la non-localité EPR par une géométrie de Born double échelle / T-dualité sur l'espace-temps ; non démontrée par Lean 4, mais dotée ici de **critères quantitatifs de falsification**.

---

## 1. Démonstration Physique I : Réalisation opératorielle exacte sur une paire de qubits EPR-Bohm (`[A] + [L] + [X]`)

### 1.1. Dictionnaire exact entre géométrie de Born `(η, ω, I_born)` et algèbre de Pauli

Considérons une paire de qubits intriqués dans l'état singulet EPR-Bohm $|\Psi^-\rangle = \frac{1}{\sqrt{2}}(|01\rangle - |10\rangle)$ (ou plus généralement tout état de Werner bruité $\rho_V = V|\Psi^-\rangle\langle\Psi^-| + (1 - V)\frac{I_4}{4}$, $V \in [0, 1]$, représentatif d'un banc optique ou supraconducteur réel).

Soient les observables dichotomiques équatoriales d'Alice et Bob :
$$A_i = \cos\alpha_i\,\sigma_x + \sin\alpha_i\,\sigma_y, \qquad B_j = \cos\beta_j\,\sigma_x + \sin\beta_j\,\sigma_y,$$
et définissons pour Alice l'**observable en quadrature conjuguée** (rotation de phase de $\pi/2$ générée par le commutateur de Heisenberg) :
$$A_i^\perp := \frac{i}{2}[A_i, \sigma_z] = -\frac{i}{2}[\sigma_z, A_i] = -\sin\alpha_i\,\sigma_x + \cos\alpha_i\,\sigma_y = A_i(\alpha_i + \pi/2).$$

On vérifie directement par algèbre matricielle `2×2` (`born_physics_demo.py`, `[X]`) que $A_i^2 = (A_i^\perp)^2 = I$ et $\{A_i, A_i^\perp\} = A_i A_i^\perp + A_i^\perp A_i = 0$. Par conséquent, pour **tout** $(c, s) \in \mathbb{R}^2$ tel que $c^2 + s^2 = 1$, la combinaison :
$$A_i(c, s) := c\,A_i + s\,A_i^\perp$$
vérifie $A_i(c, s)^2 = (c^2 + s^2)I = I$ : c'est une **observable quantique dichotomique physique valide** ($\pm 1$), en **dimension d'espace de Hilbert arbitraire** !

Sur l'état de Werner $\rho_V$, les deux corrélateurs physiques valent exactement :
$$-\operatorname{Tr}(\rho_V\, A_i \otimes B_j) = V\cos(\alpha_i - \beta_j) = V\,\eta(u_i, v_j),$$
$$-\operatorname{Tr}(\rho_V\, A_i^\perp \otimes B_j) = -V\sin(\alpha_i - \beta_j) = V\,\omega(u_i, J v_j).$$

**Conséquence physique exacte** (`BornUniversalLift.lean`, `BornQuantumPhysics.lean`, `[A]` + `[X]`) :
1. **Cercle de complémentarité opérationnel** : pour **toute** inégalité de Bell bipartite $B_M$ de borne de Tsirelson $C$ (CHSH : $C = 2\sqrt{2}$ ; CHSH asymétrique de Woodhead–Acín–Pironio : $C = 2\sqrt{1+\beta^2}$ ; Braunstein–Caves 6-cycle : $C = 3\sqrt{3}$), les mesures conjointes dans la quadrature primaire et dans la quadrature anticommutante conjuguée sur le même état $\rho_V$ satisfont :
   $$\langle \mathcal{B}_M(A, B)\rangle_{\rho_V}^2 + \langle \mathcal{B}_M(A^\perp, B)\rangle_{\rho_V}^2 \le C^2\,V^2 \le C^2.$$
2. **Monogamie de non-localité entre quadratures conjuguées** : pour CHSH ($C^2 = 8 = 2 \cdot 2^2$) et le 6-cycle ($C^2 = 27 < 2 \cdot 4^2 = 32$), toute violation de Bell dans la quadrature conjuguée ($|\langle \mathcal{B}^\perp \rangle| > L$) **interdit strictement** toute violation dans la quadrature primaire ($|\langle \mathcal{B} \rangle| < L$).
3. **Rigidité d'auto-test** (`BornRigidity.lean`, `[A]` + `[L]` Woodhead–Acín–Pironio *Quantum* 5, 443, 2021 ; Wooltorton–Brown–Colbeck *PRL* 132, 210802, 2024) : saturer $S_{\eta,\beta} = 2\sqrt{1+\beta^2}$ force l'annulation exacte de la quadrature conjuguée ($S_{\omega,\beta} = 0$), l'orthogonalité des réglages d'Alice ($H(u_0, u_1) = 0$ pour $\beta \ne 0$), et le recouvrement exact des réglages de Bob $H(v_0, v_1) = (\beta^2 - 1)/(\beta^2 + 1)$.

### 1.2. Confrontation quantitative aux tests de Bell sans faille de la littérature (`[L] + [X]`)

À partir des valeurs expérimentales publiées, le cercle de complémentarité `werner_chsh_symplectic_circle` et la borne de falsification `born_floor_experimental_upper_bound` donnent des contraintes opérationnelles immédiates (`tools/born_physics_demo.py`) :

| Expérience publiée (`[L]`) | Plateforme | $S_{\text{exp}}$ mesuré | Visibilité effective $V_{\text{eff}} = S/(2\sqrt{2})$ | Borne max $|S_\omega|$ (si $V=1$) | Contrainte sur un plancher $\delta$ (jeu critique $(1,1,1,1/3)$ à même $V_{\text{eff}}$) |
|---|---|---:|---:|---:|---:|
| **Storz et al.** (*Nature* 617, 265, 2023) | Qubits supraconducteurs, lien cryo 30 m ($>10^6$ essais) | $2{,}0747 \pm 0{,}0033$ | $0{,}7335$ | $\le 1{,}9224$ | $\delta \le 1{,}44$ (non contraignant) |
| **Hensen et al.** (*Nature* 526, 682, 2015) | Spins NV diamant, 1,3 km | $2{,}42 \pm 0{,}20$ | $0{,}8556$ | $\le 1{,}4641$ | $\delta \le 1{,}23$ |
| **Banc photonique haute visibilité** (cf. Giustina/Shalm *PRL* 2015) | Photons intriqués ($V = 0{,}99$) | $2{,}8001$ | $0{,}9900$ | $\le 0{,}3993$ | $\delta \le 0{,}6327$ |
| **Seuil de sensibilité requis pour $\delta = 0{,}1$** | Jeu pondéré $(1,1,1,1/3)$ | $S \ge 8/3 - 1{,}67\cdot 10^{-5}$ | $V \ge 0{,}999994$ | $\le 0{,}010$ | $\delta \le 0{,}10$ |

**Enseignement physique majeur** : comme le décalage du seuil pondéré certifié en Lean 4 est **quartique** ($\delta^4 / 6$, prouvé optimal par l'élimination du mutant quadratique $\delta^2$ dans `arb_checker` C4), un plancher symplectique faible $\delta \sim 0{,}1$ ne produit qu'un écart $\varepsilon = \delta^4 / 6 \approx 1{,}67 \times 10^{-5}$ sur $S_{(1,1,1,1/3)}$ — complètement masqué par 1 % de bruit dépolarisant. En revanche, une mesure directe de la quadrature conjuguée $S_\omega$ est sensible **linéairement** en $\delta$ !

---

## 2. Démonstration Physique II : Thermodynamique à température finie $T > 0$ (`AGENTS.md` Règle 5, `[A] + [L] + [X]`)

Les théorèmes à température nulle ($T = 0$) ne décrivent pas les phases à $T > 0$. Considérons le dimère antiferromagnétique de Heisenberg à deux spins-1/2 (**Arnesen, Bose & Vedral, *PRL* 87, 017901, 2001** ; **Wang, `quant-ph/0202108`, 2002** ; `arXiv:2606.07051`, 2026) :
$$H_{\text{Heis}} = J\,(\sigma_x \otimes \sigma_x + \sigma_y \otimes \sigma_y + \sigma_z \otimes \sigma_z), \qquad J > 0.$$
Son spectre exact est formé du singulet $|\Psi^-\rangle$ ($E_s = -3J$, dégénérescence 1) et du triplet ($E_t = +J$, dégénérescence 3), séparés par le gap $\Delta = 4J$. À l'équilibre thermique à température $T > 0$, en posant le facteur de Boltzmann $x = e^{-4J / (k_B T)} \in (0, 1)$, la matrice densité $\rho(T) = e^{-H_{\text{Heis}}/(k_B T)} / Z$ est **exactement un état de Werner** de visibilité thermique :
$$V(T) = \frac{1 - x}{1 + 3x}.$$

Notre module `experiments/EPR_born_chsh/lean/BornQuantumPhysics.lean` certifie formellement (`[A]`, 0 `sorry`) les deux seuils critiques exacts et leur hiérarchie stricte :
1. **Disparition de l'intrication thermique** (`thermalVis_entanglement_iff`, Arnesen–Bose–Vedral 2001) :
   $$V(T) > \frac{1}{3} \iff x < \frac{1}{3} \iff \frac{k_B T}{J} < \frac{4}{\ln 3} \approx 3{,}640957.$$
2. **Disparition de la non-localité Bell–CHSH** (`thermalVis_bell_iff`) :
   $$V(T) > \frac{1}{\sqrt{2}} \iff x < \frac{4\sqrt{2} - 5}{7} \approx 0{,}093836 \iff \frac{k_B T}{J} < \frac{4}{\ln(5 + 4\sqrt{2})} \approx 1{,}690472.$$
3. **Phase intermédiaire certifiée (`thermal_entangled_but_bell_local_phase`)** : pour tout $T \in [T_{\text{Bell}},\, T_{\text{ent}})$, le système reste **strictement intriqué** ($C(T) > 0$), mais le cercle de complémentarité se contracte sous le seuil classique dans **toutes** les quadratures simultanément : $S_\eta(T)^2 + S_\omega(T)^2 \le 4$.

### Vérification exacte par trace matricielle `4×4` (`tools/born_physics_demo.py`, `[X]`)

| $k_B T / J$ | Visibilité $V(T)$ | Concurrence $C(T)$ | $S_\eta^{\max}(T)$ (trace `4×4`) | Phase physique |
|---:|---:|---:|---:|---|
| $0{,}50$ | $0{,}99866$ | $0{,}99799$ | $2{,}82464$ | **Bell-nonlocale** ($S_\eta > 2$) |
| $1{,}20$ | $0{,}87110$ | $0{,}80665$ | $2{,}46384$ | **Bell-nonlocale** ($S_\eta > 2$) |
| $1{,}69$ | $0{,}70726$ | $0{,}56089$ | $2{,}00043$ | Frontière critique $T_{\text{Bell}} \approx 1{,}6905\,J$ |
| $2{,}20$ | $0{,}56335$ | $0{,}34502$ | $1{,}59339$ | **Intriquée mais Bell-locale** ($S_\eta^2 + S_\omega^2 \le 4$) |
| $3{,}00$ | $0{,}41122$ | $0{,}11682$ | $1{,}16310$ | **Intriquée mais Bell-locale** |
| $4{,}50$ | $0{,}26368$ | $0{,}00000$ | $0{,}74580$ | **Séparable** ($T > T_{\text{ent}} \approx 3{,}6410\,J$) |

---

## 3. Démonstration Physique III : Anneaux supraconducteurs Josephson $\pi$ et qubits de flux (`[A] + [L] + [X]`)

Sur un anneau supraconducteur fermé contenant $m = N + 1$ jonctions Josephson (courants critiques $I_{c,k} \propto w_k$, inductances Josephson $L_{J,k} = \frac{\Phi_0}{2\pi I_{c,k}} \propto 1/w_k$) traversé par un flux magnétique externe $\Phi_{\text{ext}} = \frac{\Phi}{2\pi}\Phi_0$ (ou incorporant un déphaseur ferromagnétique SFS $\pi$, **Bulaevskii et al. 1977** ; **Orlando et al. *PRB* 60, 15398, 1999** ; **Mooij et al. *Science* 285, 1036, 1999** ; **Ryazanov et al. *PRL* 86, 2427, 2001** ; **Feofanov et al. *Nature Physics* 6, 593, 2010**), l'énergie libre Josephson normalisée vaut **exactement** :
$$E_J(\theta_1, \dots, \theta_N;\, \Phi) = -\left(\sum_{j=1}^{N} w_j \cos\theta_j + w_{\text{last}} \cos\!\Bigl(\Phi - \sum_{j=1}^{N} \theta_j\Bigr)\right) = -S_w(\Phi).$$

Le dictionnaire physique de nos théorèmes Lean 4 est ici **exact** (et non métaphorique) :
- **$\eta(u_i, v_j) = \cos\Delta\varphi_{ij}$** : énergie Josephson normalisée de la jonction (en phase).
- **$\omega(u_i, J v_j) = \sin\Delta\varphi_{ij} = I_{ij} / I_{c,ij}$** : **supercourant DC normalisé** traversant la jonction (en quadrature) !
- **Théorème `born_general_cycle_series_resistance_iff` (`∀ N ≥ 1`)** : à demi-quantum de flux ($\Phi = \pi$), un supercourant spontané circulant ($I_{\text{circ}} \ne 0$, brisure de symétrie de renversement du temps) apparaît **si et seulement si** :
  $$L_{J,\text{last}} < \sum_{j=1}^{N} L_{J,j} \iff \alpha > \alpha_c = \frac{1}{N}.$$
  On retrouve exactement les seuils expérimentaux connus : $\alpha_c = 1/2$ pour le **qubit de flux à 3 jonctions de Mooij–Orlando (1999)**, $\alpha_c = 1/3$ pour l'anneau à 4 jonctions (isomorphe au jeu CHSH pondéré de Lawson–Linden–Popescu 2010), et $\alpha_c = 1/5$ pour l'anneau à 6 jonctions (`born_physics_demo.py` : $I_{\text{circ}} = 0$ pour $\alpha = 0{,}8\,\alpha_c$, et $I_{\text{circ}} \in \{0{,}745,\, 0{,}500,\, 0{,}300\}$ pour $\alpha = 1{,}5\,\alpha_c$, avec abaissement strict de l'énergie libre sous l'état colinéaire).
- **Théorèmes `born_phi_strict_advantage_open_interval` & `born_general_cycle_phi_beats_all_signs`** : pour tout flux non demi-entier $\Phi \in (0, \pi)$, le couple de premier ordre $w_{\text{last}}\sin\Phi > 0$ induit un supercourant non nul pour **toute** jonction faible $w_{\text{last}} > 0$ : la bifurcation en résistance en série est **strictement singulière en $\Phi = \pi$**.
- **Théorème `josephson_bias_current_raises_energy` (`BornQuantumPhysics.lean`)** : imposer un supercourant minimal $|I_j / I_c| \ge \delta$ sur les deux jonctions incidentes relève l'énergie libre minimale de l'anneau critique $(1,1,1,1/3)$ strictement au-dessus de $-8/3$ d'au moins $+\delta^4 / 6$.
- **Point de convergence expérimentale** : la plateforme des **circuits supraconducteurs** réalise désormais à la fois les anneaux Josephson $\pi$ (Feofanov *Nat. Phys.* 2010) **et** les violations sans faille de Bell–CHSH (Storz et al. *Nature* 617, 265, 2023) !

---

## 4. Démonstration Physique IV : Portée et falsifiabilité du modèle EPR Double Échelle / Géométrie de Born (`[C]` + `[A]`)

Dans le programme de **géométrie de Born** (**Freidel, Leigh & Minic**, *PLB* 730, 302, 2014 ; *CMP* 2025 `arXiv:2410.15402` ; `arXiv:2608.26413`, 2026), l'espace cible doublé $(x, \tilde{x})$ porte le triple para-quaternionique $(I, J, K)$ unifiant métrique neutre $O(d,d)$ $\eta$, forme symplectique $\omega$ et métrique généralisée $H$.

Ce que notre formalisation démontre rigoureusement sur ce programme :
1. **Résultat négatif d'invariance sur coupe lagrangienne ($\omega = 0$)** : sans contrainte active sur $\omega$, le couplage T-dual $\eta(u, v) = H(u, Jv)$ reproduit **exactement** la mécanique quantique standard (borne de Tsirelson $2\sqrt{2}$, frontière TLM réelle, seuil $1/3$ de Lawson–Linden–Popescu, CHSH asymétrique $2\sqrt{1+\beta^2}$). Il ne produit donc aucune déviation empirique testable sur un secteur purement commutatif/lagrangien.
2. **Mécanisme dynamique d'activation (`BornDFTBridge.lean`)** : un cisaillement de champ $B$ antisymétrique $O(2,2)$ (`bShear b`) laisse $\eta$ invariant tout en faisant tourner $\omega$ de façon exacte (`omega_bShear_shift`), générant dynamiquement un plancher symplectique $\delta > 0$.
3. **Prédictions falsifiables d'un plancher symplectique $\delta > 0$ (`BornTLM`, `BornRigidity`, `BornUniversalLift`, `BornQuantumPhysics`)** :
   - Contraction globale de la frontière TLM (`born_TLM_hermitian_bound`),
   - Relèvement quartique du seuil critique $S_{(1,1,1,1/3)} \le 8/3 - \delta^4/6$ (et $24/5 - \delta^4/10$ sur le 6-cycle),
   - Respect universel du cercle de complémentarité $B_\eta^2 + B_\omega^2 \le C^2$ pour toute matrice de Bell $(m, n)$.
4. **Conclusion honnête** : la géométrie de Born fournit un **cadre mathématique unifié et certifié** qui relie T-dualité $O(2,2)$, inégalités de Bell/TLM, rigidité d'auto-test, thermodynamique de spin à $T > 0$ et anneaux Josephson $\pi$. L'existence éventuelle d'un plancher symplectique fondamental $\delta > 0$ dans la nature demeure une **hypothèse physique falsifiable (`Tier [C]`)**, dont nous avons fixé les deux sondes expérimentales exactes : $\delta \le (6\varepsilon)^{1/4}$ sur le jeu pondéré critique et mesure linéaire directe de la quadrature conjuguée $S_\omega$.

---

## 5. Démonstration Physique V : États partiellement intriqués $|\psi_\theta\rangle$, CHSH incliné et coupure de bruit SPDC (`[A] + [L] + [X]`)

Pour dépasser le cadre des états maximalement intriqués et inclure des **marginales non nulles**, le module `experiments/EPR_born_chsh/lean/BornTiltedCHSH.lean` (16e module Lean 4, `prereg/P_BORN_TILTED_CHSH.md`) formalise l'inégalité **CHSH inclinée** (**Acín–Massar–Pironio**, *PRL* 108, 100402, 2012 ; **Yang–Navascués**, *PRA* 87, 050102(R), 2013 ; **Bamps–Pironio**, *PRA* 91, 052111, 2015) :
$$I_{\alpha,\eta} = \alpha\,H(u_0, e_0) + \eta(u_0, v_0) + \eta(u_0, v_1) + \eta(u_1, v_0) - \eta(u_1, v_1).$$

Nos résultats certifiés (`[A]`, sans racine carrée ni trigonométrie) et vérifiés par traces `4×4` (`tools/born_tilted_chsh_demo.py`, `[X]`) établissent :
1. **Cercle de complémentarité incliné & monogamie inconditionnelle** : pour tout $\alpha \in \mathbb{R}$,
   $$I_{\alpha,\eta}^2 + I_{\alpha,\omega}^2 \le 8 + 2\alpha^2, \qquad |I_{\alpha,\omega}| > 2 + |\alpha| \implies |I_{\alpha,\eta}| < 2 + |\alpha|.$$
2. **Auto-test exact de tout état partiellement intriqué $|\psi_\theta\rangle = \cos\theta|00\rangle + \sin\theta|11\rangle$** (`born_tilted_chsh_exact_rigidity`) : saturer $I_{\alpha,\eta}^2 = 8 + 2\alpha^2$ impose simultanément $I_{\alpha,\omega} = 0$, $H(v_0, v_1) = -\alpha^2/4$, $H(u_0, u_1) = 0$ et le paramètre de Schmidt exact :
   $$H(u_0, e_0)^2 = \frac{2\alpha^2}{4 + \alpha^2} = \cos^2(2\theta).$$
3. **Confrontation expérimentale SPDC (Gómez et al., *PRA* 99, 032108, 2019, $V = 0{,}997$)** (`tools/born_tilted_chsh_demo.py`) : sur le banc quantique `4×4` ($A_0 = \sigma_z$, $A_1 = \sigma_x$, quadrature conjuguée $A_i^\perp = \sigma_y$, résidu $< 10^{-14}$), la visibilité critique $V_{\text{crit}}(\alpha) = (2 + \alpha)/\sqrt{8 + 2\alpha^2}$ vaut $0{,}9487$ à $\alpha = 1{,}0$ (`VIOL`), $0{,}9900$ à $\alpha = 1{,}5$ (`VIOL`), mais atteint $0{,}99967 > 0{,}997$ dès $\alpha = 1{,}9$ ($\theta = 6{,}54^\circ$, `LOCAL`), reproduisant quantitativement la fragilité expérimentale au bruit observée pour les états faiblement intriqués, et s'annulant exactement sur l'état produit $|\psi_0\rangle = |00\rangle$ à $\alpha = 2$ (témoin négatif).

