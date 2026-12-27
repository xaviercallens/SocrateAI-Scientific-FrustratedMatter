#!/usr/bin/env python3
"""Generate experiments/H_first_zero_height/verify_agy/bohr_mutants.rs from
experiments/B_bohr_frontier/rust/src/main.rs (without modifying main.rs), adding VERIFY_MUTANT hooks:
  - VERIFY_MUTANT=state_dep_step : proposal width uses current |F| instead of fixed level threshold `thr`
                                   without a Hastings ratio (violates detailed balance, concentrates near |F|=0).
  - VERIFY_MUTANT=freeze_ge7     : MCMC sweep updates only j in 0..3.min(np) (primes 2, 3, 5), freezing all
                                   1226 primes p >= 7 after level 0 (bypasses 3-prime toy K1 by construction).
"""
with open("experiments/B_bohr_frontier/rust/src/main.rs", "r", encoding="utf-8") as fh:
    src = fh.read()

old = (
    "for j in 0..np { let step = (kap[j] * thr / sens[j].max(1e-300)).min(PI); "
    "let d = step * (2.0 * rnd() - 1.0); let g = st.trial(j, d, f); tot += 1; totj[j] += 1;"
)
new = """let mut_mode = std::env::var("VERIFY_MUTANT").unwrap_or_default();
let j_lim = if mut_mode == "freeze_ge7" { 3.min(np) } else { np };
for j in 0..j_lim {
    let scale = if mut_mode == "state_dep_step" { (f.0 * f.0 + f.1 * f.1).sqrt() } else { thr };
    let step = (kap[j] * scale / sens[j].max(1e-300)).min(PI);
    let d = step * (2.0 * rnd() - 1.0); let g = st.trial(j, d, f); tot += 1; totj[j] += 1;"""

assert old in src, "Expected MCMC inner loop not found in main.rs"
mut_src = src.replace(old, new, 1)

with open("experiments/H_first_zero_height/verify_agy/bohr_mutants.rs", "w", encoding="utf-8") as out:
    out.write(mut_src)
print("Generated experiments/H_first_zero_height/verify_agy/bohr_mutants.rs")
