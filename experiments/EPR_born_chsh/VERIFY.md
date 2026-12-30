# Independent V2 replay and referee notes: EPR Born-CHSH (FrustratedMatter)

- **Verifier:** Claude (Anthropic) on node1, on the owner's request of 29 Dec 2026. The producer was agy (Gemini), so the verifier is from another model family.
- **Not a human review. No tier is promoted and nothing is published here:** tier promotion and the Zenodo "Publish" stay with the owner.

## 1. What was replayed

- **Repository:** `xaviercallens/SocrateAI-Scientific-FrustratedMatter`, fresh clone from GitHub.
- **Tag:** `v1.0.1-epr-born-chsh` = `f26f5f246e007b780a0f08c0b3b2c41bf332b467`, the `main_sha` of the AMCP request.
- `v1.0.0-epr-born-chsh` (`670781a`) differs from it only by `paper/*` (3 files); `experiments/` is identical, so this replay covers both tags.
- **Command:** `bash experiments/EPR_born_chsh/tools/verify_all.sh` (unchanged), with `CARGO_TARGET_DIR` on the data disk.
- **Toolchain and Mathlib:** Lean toolchain `v4.26.0` installed by elan. Mathlib `v4.26.0` cloned, and its cache fetched by the script (no local copy existed).
- **Paper hashes:** they match the request: PDF `82b925da…0cdf`, TeX `f6b592e5…aaf5`.

| Step | Result |
|---|---|
| 1. SHA-256 of the 10 preregistrations | 10/10 OK |
| 2. Lean corpus hygiene gate (`--self-test --strict`) | pass |
| 3. Python cross-validation and the 4x4 demos | `BORN_TLM_RIGIDITY_CROSSVAL_OK`, `BORN_UNIVERSAL_LIFT_CROSSVAL_OK`, `BORN_PHYSICS_DEMO_OK`, `BORN_TILTED_CHSH_DEMO_PASSED` |
| 4. Lean 4.26.0 + Mathlib, 16 targets | `Build completed successfully (7774 jobs)`, 0 warnings in the log |
| 5. Arb 256-bit checker | `cargo test`: 9 passed, 0 failed; run: C1-C8 all `[OK]`, `ALL_ARB_TIER_B_CHECKS_PASSED` |
| End | `=== ALL_INDEPENDENT_V2_REPLAY_CHECKS_PASSED ===`, exit 0 |

Log: `verify_all.log` (sha256 `94edfac3…`, 516 lines).

## 2. Checks of my own (not in verify_all.sh)

- **Forbidden tokens:** a grep of the 16 `.lean` files for `sorry`, `axiom`, `admit`, `native_decide`, `implemented_by` and `@[extern]` finds 0 occurrences.
- **Theorem count:** 204 `theorem`/`lemma` declarations, as the paper says.
- **Axiom audit:** `#print axioms` on every declaration, in one file importing the 16 modules (sha256 `058bcb73…`).
  - 182 of 204 resolved by my script:
    - 164 depend on `[propext, Classical.choice, Quot.sound]`;
    - 9 on `[propext, Quot.sound]`;
    - 2 on `[propext]`;
    - 5 on no axiom;
    - 2 printed an empty list.
  - **0 non-standard axioms.**
  - 22 names were not resolved by my script: private declarations or scoping; this says nothing against the repository.
- **Arithmetic re-derived by hand:**
  - V(T) = (1-x)/(1+3x) for the dimer;
  - k_B T_Bell/J = 4/ln(5+4√2) and k_B T_ent/J = 4/ln 3;
  - V_eff = S/(2√2) for Storz (0.7335) and Hensen (0.8556);
  - max|S_ω| = sqrt(8 - S²) (1.9224);
  - the critical visibility formula (2+α)/sqrt(8+2α²).
  All agree with the paper.

## 3. What this replay does NOT show

- **"56/56 fail-closed mutants killed"** (abstract, §2, §6) is **not replayable**: `tools/` holds no mutation script, and `verify_all.sh` does not run mutants. The definition of tier [A] in §2 requires "100% fail-closed mutation rejection", so this part of [A] rests on the producer's word only.
- **"17/17 pytest tests"** (abstract): `verify_all.sh` runs no pytest suite, so I did not check it.
- **No `lake-manifest.json` is committed.** Mathlib is pinned by the tag `v4.26.0`, but its dependencies are resolved at build time. The replay worked today; committing the manifest would make it exact.

## 4. Referee notes on the paper (hostile reading)

Major:

1. **The "symplectic" Bell value is a rotated Bell value.** Since ω(u, Jv) = H(Iu, Jv) = η(Iu, v), one has B_ω(u, v) = B_η(Iu, v).
   - The complementarity circle B_η² + B_ω² ≤ C² is the bound C applied to the rotated strategy cos·u + sin·Iu, maximised over the angle. It is correct, and elementary once written this way.
   - Physically, §4 says it too: A⊥ = A(α + π/2), so S_ω is the CHSH value of Alice's settings turned by 90°.
   - The paper should state this plainly. "Universal lifting theorem", "monogamy" and "dimensional collapse" read as new structure; the text should explain why they are more than this identity, or present them as corollaries.
   - I did not search the literature for this corollary.
2. **The physical identifications are modelling choices, not theorems.**
   - The choices: ω = I/I_c for Josephson rings, E_J = -S_w(Φ), and "spacetime enforces a symplectic floor".
   - They are labelled `proposed A+L+X`. The Lean theorems are algebraic; each identification is a hypothesis (tier C, as the box on page 1 itself says for the floor).
   - Label each physical sentence by its weakest link.
3. **The experimental table goes outside the theorem's domain.** δ_max = 1.44 and 1.23 are reported for Storz and Hensen, but Theorem 4.2 assumes δ² ≤ 1. These rows should say "no constraint (outside the hypothesis)" rather than give a number.
4. **Tags.**
   - The request names tag `v1.0.0-epr-born-chsh` with `main_sha` `f26f5f2`, but that tag is `670781a`.
   - §7 item 2 asks for the replay on `v1.0.0`, while the paper itself exists only from `v1.0.1`.
   - The code is identical, as noted in section 1, but the paper should cite the tag that contains it.

Minor:

5. Citation `ZY26` (arXiv:2604.03884, April 2026): I could not check it from here. `CMP25` has no authors.
6. "0 warnings": confirmed for this build log.
7. "all ≤ 390 lines": not checked.

## 5. Verdict

**Replay: PASS.** The script, the Lean build, the Arb checker and the Python checks all pass at `f26f5f2`, and my own axiom audit and token scan are clean.

**Paper: ACCEPT WITH CORRECTIONS.** Corrections M1-M4 are needed before Zenodo publication. The mutation claim should either be made replayable (a script in `tools/` called by `verify_all.sh`) or worded as unverified.

**Not decided here:** promotion of the `Born*` modules to tier [A] and of `arb_checker/` to [B], and the click on Zenodo "Publish". Those are the owner's.
