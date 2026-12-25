# DRAFT, not frozen — P-F3: number of zeros from the mean motion (submitted to the owner, 25 Dec 2026)

Status: **the only one of the three with a test that can fail.** No run until the owner freezes it, with or without changes.
FOUNDATIONS ids: none here; source statements are in article 1 (certified counts) and in Jessen–Tornehave (1945), which article 1
cites from bibliographic data only: **that reference must be read first** (blocking, as in the brief of 23 Dec).

Hypothesis. For an almost periodic Dirichlet series the number of zeros with sigma_1 < Re s < sigma_2 and 0 < t < T is
T (phi'(sigma_2) - phi'(sigma_1)) / (2 pi) + o(T), where phi(sigma) is the mean of log|Z(sigma + it)| over t, equal to the
average of log|Z| over the Bohr torus. So a number computed on the torus, with no zero search, predicts the certified counts.

Route. (1) Read Jessen–Tornehave for the exact statement and its hypotheses. (2) Compute phi'(sigma) at sigma = 1.55 and at the
right edge of each window by quasi-Monte-Carlo integration on the torus of the truncated series used in article 1, with an error
bar from independent replications (Rust if a run exceeds 20 s; float, tier X). (3) Compare with the certified counts.

Frozen-to-be thresholds (to be confirmed by the owner before any run):
- F3-a, rock salt, window 1.55 <= sigma <= 2.30, 0 < t <= 16.1 T_2 (certified count 7): held if |predicted - 7| <= 3.
- F3-b, zinc blende, 1.55 <= sigma <= 2.20, 200 <= t <= 360 (certified count 11): held if |predicted - 11| <= 4.
- F3-c, CsCl, 1.55 <= sigma <= 2.31, 200 <= t <= 500 (certified count 9): held if |predicted - 9| <= 3.
- Refuted if two of the three fail. Inconclusive if the replications disagree by more than the tolerance.
- Positive control: the same code on -6 + 12·2^(-s) + 8·3^(-s) (three terms), against a direct count of its zeros in a window.
- Negative control: the right-hand derivative phi'(sigma) at sigma = 2.5 must give zero predicted zeros beyond 2.24.

Rough estimate before the prediction (Claude, 25 Dec 2026, no computation): the windows are finite and the o(T) term is not
controlled, so agreement within about a third is the most that can be expected; I expect F3-a and F3-b to hold and give even
odds for F3-c, because the CsCl zeros are the ones that do not follow the beat.

What a positive result would NOT show: that the zeros are Fisher zeros of a physical ensemble; that the density formula holds
at the edge sigma = 3/2, where the series stops converging absolutely.
Budget: 2 CPU hours. Tiers expected: L for the formula once read, X for the numbers.
