# Track M — log (25 Dec 2026)

Prereg: `prereg/M_moebius_zeros.md` (sha256 in `prereg/SHA256_2026-12-23.txt`), committed before any run (commit 71a44a4).
Literature first: `docs/LITERATURE_2026-12-23.md` (commit f6052db).

1. Trial round, N = 1e5, 0.2 s. All controls run.
2. **Control failed at the trial round, recorded as it was** (`out/check_exact_trial_v1.txt`): the exact check reported
   "FAILED" because one exact coefficient is zero (b_1887 = 0) while the float value is -1.5e-15. The brief asks for a
   *relative* gap below 1e-10, which is undefined at an exact zero. Amendment, made before the full run: at an exact zero the
   float value is printed and must be below 1e-10 times the smallest nonzero |b_m|, m <= 2000. The 1,891 nonzero coefficients
   passed in both versions (worst relative gap 7.7e-15). The threshold 1e-10 itself is unchanged.
3. Full run, N = 1e7, one core, 1 min 57 s (`out/run_nacl_1e7.txt`).
4. Controls (`out/controls.txt`): exact check passed; negative control (c_2 -> -c_2 in the Rust code only) makes the exact
   check fail with a gap of 5.8e2, and pass again when the same flip is made on the exact side; reference values of Z by the
   theta representation reproduce the Madelung constant to 9e-18 and the published values at s = 3/2 and 3 (arXiv:2202.01392).
5. Deviation from the brief: cores 4 and 5 instead of 2 and 3 (stated in `prereg/README_2026-12-23.md` before the run).
6. M4 not run: not executable as preregistered (see RESULT.md).
7. The "reading without prediction" (largest real part of a zero up to t = 200) was taken from article 1 (Table 2 and
   `data/zeros/nacl.json` of the source repository), not recomputed with the certifier.
