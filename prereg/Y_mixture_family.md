# Y preregistration: from "every screening" to a family of pair potentials (27 Dec 2026)

Author: Claude Code session (written with AI assistance). No tier is set by an AI. Frozen before any computation below.

## 0. What exists already
- Track W / article 4, Section 3: D(x) = E_NaCl(x) - E_CsCl(x) > 0 for every screening x >= 0, at equal contact
  (certificate: D >= 5.10e-3 on [0, 2]; e^x D >= 3.64e-2 on [2, 8]; e^x D >= 0.2155 on [8, inf)).
- Track E: sign of each charged Epstein sum on the real axis, crystal by crystal. It does not compare two crystals at
  equal contact.
- Literature: not searched for the statement below. Nothing will be called new.

## 1. The step (a thought experiment, then a check)
The certificate is linear in the pair potential. If phi(r) = integral of exp(-k r)/r dmu(k) with mu a positive measure
(that is, r*phi(r) completely monotone), and the lattice sums converge absolutely, then by Tonelli
E_NaCl[phi] - E_CsCl[phi] = integral of D(k) dmu(k) > 0.
So CsCl is below NaCl at equal contact for every such potential, not only for one screening length. Examples: any
positive mixture of screening lengths; exp(-k r)/r^p with p >= 1; and the inverse powers r^(-p), p > 3, with
dmu = k^(p-2) dk / Gamma(p-1) (absolute convergence needs p > 3).
This is an elementary corollary. What is checked here is that the normalisation and the exchange of sum and integral are
right, on cases where both sides can be computed independently.

## 2. Frozen predictions
- **Y1 (identity, out of sample).** For p = 6, 9, 12: D_p computed by direct lattice sums of r^(-p) (shells to R = 400,
  contact distance 1 for both crystals) equals the integral of D(k) k^(p-2) / Gamma(p-1) over k (shell sums of D for
  k >= 0.2, constant D(0.2) on [0, 0.2] with the error bar 0.0076 * 0.2^(p-1) / ((p-1) Gamma(p-1))) within a relative 5e-6.
  Fails: any of the three disagrees. Then the corollary as written, or my normalisation, is wrong.
- **Y2 (sign).** D_p > 0 for p = 3.5, 4, 5, 6, 9, 12, 24 by the integral. Fails: any D_p <= 0 (it would contradict the
  certificate).
- Producer's estimates before computing, from the first few shells by hand: D_6 about 0.2 (0.15 to 0.25); D_12 about
  0.54 (0.50 to 0.58); D_24 about 0.90.

## 3. Controls (all run, first pass included)
- C1 single-pair identity: integral of exp(-k r)/r * k^(p-2)/Gamma(p-1) = r^(-p) at r = 1.3, p = 6, relative 1e-8.
- C2 published bounds: D(k) >= 5.10e-3 at k = 0.2, 0.5, 1, 1.5, 2; e^k D(k) >= 3.64e-2 at k = 2, 3, 5, 8; e^k D(k) >= 0.2155 at
  k = 8, 12, 20, 40.
- C3 shell counts: NaCl 6, 12, 8 at 1, sqrt2, sqrt3; CsCl 8 opposite at 1, 6 like at 2/sqrt3, 12 like at 2 sqrt2/sqrt3,
  24 opposite at sqrt(11/3).
- C4 mutant: with Gamma(p) in place of Gamma(p-1), Y1 must fail.
- C5 large p: D_p tends to 1 (one half of 8 - 6); D_60 within 1e-3 of 1 by direct sum.

## 4. What a positive result would NOT show
Nothing about finite temperature, unequal charges, compression, or potentials outside the class (hard cores, brush
repulsion, non-pairwise terms, attraction that is not of this form). For 1 < p <= 3 the sums are only conditionally
convergent; the integral then defines a screened limit, which is not checked here. Not a statement about the experiment of [S].
