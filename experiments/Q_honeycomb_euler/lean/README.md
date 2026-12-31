# Lean check of track Q (self-contained project)

`HoneycombShells.lean`, namespace `FrustratedMatter.Honeycomb`. Toolchain `leanprover/lean4:v4.34.0-rc2`; Mathlib tag
`v4.34.0-rc2` (rev `85e3a25e006c35636f0e53b0e9296caca2685bc0`, pinned with its dependencies in `lake-manifest.json`).
Not built by the CI.

## Build
```
cd experiments/Q_honeycomb_euler/lean
lake exe cache get              # download the Mathlib build; do not build Mathlib from source
lake env lean HoneycombShells.lean    # prints the six `#print axioms` lines
```
(`lake build HoneycombShells` is the library target; neither command was run on this directory, see below.)
The file takes about 35 s and 5.9 GB of resident memory (about 3.3 GB of it is loading Mathlib; the rest is the bounded
`decide +kernel` check). With the range at 60 it exceeded a 6 GB cap.

## What was run (27 Dec 2026)
`lean HoneycombShells.lean` with `LEAN_PATH` pointing at an existing build of the same Mathlib revision under the same
toolchain (no `lake` invocation on this project, no Mathlib build): exit 0, no error, no warning, 34 s.
Output: `../out/lean_check.txt`. The `lakefile.lean` and `lake-manifest.json` of this directory were therefore **not**
exercised by `lake` here; the manifest is a copy of that build's manifest with the package name changed.

## Contents
| theorem | statement | kind |
|---|---|---|
| `coset_identity` | for every n: 2 c(n) = 3 r(n/3) [3 ∣ n] - r(n) | proof for all n |
| `charged_coefficients_of_r_formula` | if r(m) = 6 R(m) for every m >= 1, then c(n) = 9 R(n/3) [3 ∣ n] - 3 R(n) for every n >= 1 | proof; the hypothesis is the classical formula, not formalised |
| `r_formula_upto` | r(n) = 6 R(n) for 1 <= n <= 30 | **bounded check** (`decide +kernel`) |
| `charged_coefficients_upto` | c(n) = 9 R(n/3) [3 ∣ n] - 3 R(n) for 1 <= n <= 30 | bounded (the two above) |
| `mutant_refused` | the coefficients of 3 (3^(-s) - 1) ζ L are refused for some n <= 3 | control |
| `first_shells` | c(1..9) = -3, 0, 6, -3, 0, 0, -6, 0, 6 | control (agrees with the Python enumeration) |

Here c(n) = #A_n - #B_n, r(n) = #{x in Z[w] : |x|^2 = n}, R(n) = sum over d | n of chi_-3(d); A, B are the cosets
a + b = 0, 1 (mod 3) of the point a + b w. `#print axioms`: propext, Classical.choice, Quot.sound for all six; no `sorry`,
no `native_decide`.
