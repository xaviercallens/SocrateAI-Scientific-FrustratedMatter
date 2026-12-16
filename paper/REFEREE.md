# Referee report on `frustrated_matter.tex`, `matiere_frustree_fr.tex` and `zenodo.json`

Date: 2026-12-16. Referee: an AI agent session (Claude) that wrote none of the article. Not a human referee.
Object: commit e4d3fe4. No computation of the experiments was re-run; no tier is changed.

## Verdict

**Accept with notes, after the corrections below (applied in the same commit as this report).** The theorems, numbers
and figure match the verified results. The corrections are narrowings, qualifiers and references. The article is not
ready to publish until the owner has decided the points of the last section.

## What was wrong, and what was changed (both languages)

| # | problem | change |
|---|---|---|
| 1 | The abstract said "at a particular density the problem becomes self-dual" and stated the ground state, the stability and the coexistence comparison without the amplitude condition. They hold only for `A2/A1 = (s1/s2)^{3/2}`. | Condition added; "at the self-dual point" on each result; tiers added in the abstract. |
| 2 | The imported theorems were cited as FO **v3.5.0** (10.5281/zenodo.25251979). `experiments/F15_night` is not in the tag v3.5.0: it holds the proof for the window `(a_c, 10.79296875]`, so Theorem 3 as stated was not in the cited release. | Cite v3.6.0, 10.5281/zenodo.25276092 (DOI as recorded in the FO repository; Zenodo was not contacted). |
| 3 | "Every transition of the path ground state is first order for a >= 1" is wider than what F12-H2 proves (no continuous detachment from FCC or BCC, no tricritical point; global path transitions certified only locally). The sentence follows FOUNDATIONS T6. | Replaced by the narrower statement. |
| 4 | Cluster result stated for "cluster configurations"; it is proved for periodic ones. | "Periodic" added (text and table). |
| 5 | Gaussian core model behaviour in the introduction read as established. | "Expected"; numerical evidence, and the 2026 preprint for the lattice case. |
| 6 | Local minimum: kind of perturbation not said. "First order" without "fixed density". The verifier's 81-row check is along the Bain path only. Reading the certified points as statements about v(r) uses the dictionary [C]. The BCT strip sentence had no tier. | Qualifiers added. |
| 7 | Torquato-Stillinger: "coexistence is FCC/BCC" and the meaning of "ground state" are readings. | Said to be our reading. |
| 8 | Figure caption did not give the unit of the panel widths, and only the narrowest strip was said to be drawn thicker. | Caption completed. |
| 9 | Several references had only surnames or an arXiv number. | Titles, authors and journal data added from the arXiv listings. |
| 10 | Disclosure and limitations did not mention this review. | Added. |
| 11 | `zenodo.json`: "the ground state", phonon result without the self-dual point. | "Unique lattice ground state", "at the self-dual point", "floating-point". |

## What was checked

- Claims, tiers, hypotheses against FOUNDATIONS.md and RESULT.md + VERIFY.md of P0, P1, P2, P5.
- Imported theorems against the FO result and verification files (statements and verdicts, read selectively), and
  their presence in the FO release tags.
- Thresholds 0.9584 and 1.0434; the five certified points and their table; strip areas, widths and relative widths,
  recomputed from `boundaries.csv`; the figure (viewed) against these.
- EN against FR: same citations, references, labels, tiers and numbers. Both compile with `latexmk -xelatex`, no
  undefined reference, no overfull box.
- arXiv listings of the cited preprints and papers with an arXiv number (CKS09, CK08, TS08, TZS11, BP18, CS07, CSch,
  Höhn, both Luo-Wei, PSM09, PCF09, WLL99). Text passages read for Höhn (dual packing problem), Luo-Wei 2609.17356
  (mixtures crossing the transition: no conclusion), Bétermin-Petrache, Prestipino et al.

Not checked: CS94, BM89, Martinet's book (not accessed by anyone); GLKL04; the journal reference of TZS11; the
quotations of Torquato-Stillinger (the P5 verifier checked them); no new literature search.

## What the owner must decide

1. **Torquato-Stillinger wording.** The text says the states named by the conjecture are not the lowest at that
   density, and also that no counterexample is claimed. Under reading R1 of P5 (ground state = lowest energy over all
   configurations at fixed density) the first statement does contradict the conjecture's candidates (P5 VERIFY N8).
   Keep the cautious wording, say it openly after a human review, or remove the comparison.
2. **Push before publishing.** The article sends readers to the repository for code and data; the article, figure
   script and PRIOR_ART commits are local only. Check that the repository is public.
3. **Licence** (CC-BY-4.0 proposed, repository is MIT) and removal of the `notes` field of `zenodo.json`.
4. **Human review** of the tiers, of the sources not accessed, and a forward-citation search before any priority
   claim. The literature review is in `docs/PRIOR_ART.md`, not in `docs/LITERATURE.md` as AGENTS rule 7 asks, and has
   not been checked by a second agent.
5. **Files outside `paper/`, not edited here:** FOUNDATIONS.md still names FO v3.5.0 as source (see point 2 of the
   table above); T6 there is worded more widely than F12-H2 (point 3); `docs/DICTIONARY.md` D1 still gives the density
   slide in the reversed direction.
