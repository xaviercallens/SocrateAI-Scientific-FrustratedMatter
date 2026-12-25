# Track E — verification (empty: for the verifier)

Request for independent verification (another model family, or the owner). Please: (1) recompute Z on a grid of the three
intervals with your own code and another method (Ewald with a different splitting, or direct summation with acceleration) and
compare the signs and a few values; (2) read the three short proofs of RESULT.md, in particular the monotonicity used for the
enclosure near s = 3/2 and the constant 1700; (3) check that python-flint's `lower()` and `upper()` return exact end points;
(4) say whether the two code amendments made after the failed run (LOG.md, items 4 and 5) are acceptable; (5) write one mutant
of your own that the controls should catch; (6) look for the sign statement in the literature (one more query at least).
