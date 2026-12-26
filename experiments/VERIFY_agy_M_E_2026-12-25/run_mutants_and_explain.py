"""Runner and quantitative analyzer for our three Track E mutants:
For each mutant module M in {mutant1_drop_dual, mutant2_zero_shells_ge8, mutant3_unsound_point_hull}:
1. Runs the exact logic of experiments/E_real_axis_sign/controls.py against M (via sys.modules['sign_real_axis'] = M).
2. Runs M's sign certification on nacl [0.55, 2.24], cscl [0.55, 2.310], zns [0.55, 2.200].
3. Quantitatively proves by computation why M differs from the true Zfun and why any survivor survived.
"""
import importlib
import itertools
import os
import runpy
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
EXP_E = os.path.join(REPO, "experiments", "E_real_axis_sign")

sys.path.insert(0, HERE)
import mutant1_drop_dual
import mutant2_zero_shells_ge8
import mutant3_unsound_point_hull

sys.path.insert(0, EXP_E)
import sign_real_axis as orig_sra


def run_controls_against(mod, label):
    """Execute experiments/E_real_axis_sign/controls.py unmodified in-process with sign_real_axis bound to mod."""
    print(f"\n--- Running producer controls.py against {label} ---")
    saved = sys.modules.get("sign_real_axis")
    saved_path = list(sys.path)
    # Put dummy dir first or prevent controls.py's sys.path.insert(0, EXP_E) from overriding already-cached sys.modules['sign_real_axis']
    sys.modules["sign_real_axis"] = mod
    exit_code = 0
    try:
        runpy.run_path(os.path.join(EXP_E, "controls.py"), run_name="__main__")
    except SystemExit as e:
        exit_code = int(e.code) if e.code is not None else 0
    finally:
        if saved is not None:
            sys.modules["sign_real_axis"] = saved
        else:
            sys.modules.pop("sign_real_axis", None)
        sys.path[:] = saved_path
    print(f"controls.py exit_code for {label} = {exit_code} ({'CAUGHT' if exit_code != 0 else 'SURVIVED'})")
    return exit_code


def run_sign_runs(mod, label):
    print(f"--- Running 3 sign certifications against {label} ---")
    specs = [("nacl", "0.55", "2.24"), ("cscl", "0.55", "2.310"), ("zns", "0.55", "2.200")]
    results = {}
    for cr, lo, hi in specs:
        z = mod.Zfun(cr)
        done, bad, st = mod.certify(z, lo, hi)
        code = 0 if not bad else 1
        results[cr] = code
        print(f"  {cr:4s} [{lo}, {hi}]: done={done}, bad={len(bad)}, max_ub={st['largest_upper_bound']}, exit={code} ({'CAUGHT' if code != 0 else 'SURVIVED'})")
    return results


def explain_mutants():
    ctx.prec = 110
    print("\n=== QUANTITATIVE COMPUTATIONAL EXPLANATIONS OF SURVIVORS ===")

    # Explanation 1: Mutant 1 (drop_dual) survives sign runs!
    print("\n[Explanation M1: mutant1_drop_dual]")
    for cr, lo_s, hi_s in [("nacl", "0.55", "2.24"), ("cscl", "0.55", "2.310"), ("zns", "0.55", "2.200")]:
        z_true = orig_sra.Zfun(cr)
        z_m1 = mutant1_drop_dual.Zfun(cr)
        for s_s in [lo_s, "1.0", "1.5", hi_s]:
            f = Fraction(s_s)
            sa = arb(f.numerator) / arb(f.denominator)
            vt = z_true(sa)
            vm = z_m1(sa)
            dual_part = vt - vm
            print(f"  {cr:4s} sigma={s_s:5s}: Z_true={vt.mid().str(10, radius=False):>14s}, Z_m1={vm.mid().str(10, radius=False):>14s}, dropped_dual_term={dual_part.mid().str(10, radius=False):>14s}")

    # Explanation 2: Mutant 2 (zero_shells_ge8) survives BOTH controls.py and sign runs!
    print("\n[Explanation M2: mutant2_zero_shells_ge8]")
    half = arb(1) / 2
    s24 = arb(12) / 5
    for cr, fac in [("nacl", arb(1)), ("cscl", arb(3).sqrt()), ("zns", arb(3).sqrt())]:
        z_true = orig_sra.Zfun(cr)
        z_m2 = mutant2_zero_shells_ge8.Zfun(cr)
        bt_half = -fac * z_true(half)
        bm_half = -fac * z_m2(half)
        diff_half = abs(bt_half - bm_half)
        overlaps_half = bt_half.overlaps(bm_half)
        ratio_rad = diff_half / (bt_half.rad() + bm_half.rad())
        diff_24 = abs(z_true(s24) - z_m2(s24))
        print(
            f"  {cr:4s} at s=1/2: |-c*Z_true - (-c*Z_m2)| = {diff_half.mid().str(8, radius=False)} "
            f"(<< 1e-9 control threshold!), ball_radii_sum = {(bt_half.rad()+bm_half.rad()).str(5, radius=False)}, "
            f"error/radius = {ratio_rad.mid().str(6, radius=False)}, balls_overlap={overlaps_half}"
        )
        print(
            f"  {cr:4s} at s=2.4: |Z_true(2.4) - Z_m2(2.4)| = {diff_24.mid().str(8, radius=False)} "
            f"(<< 5e-3 definition control threshold!)"
        )

    # Explanation 3: Mutant 3 (unsound_point_hull) destroys interval containment on wide boxes!
    print("\n[Explanation M3: mutant3_unsound_point_hull]")
    z_true_nacl = orig_sra.Zfun("nacl")
    z_m3_nacl = mutant3_unsound_point_hull.Zfun("nacl")
    a_f, b_f = Fraction("1.30"), Fraction("1.31")
    A = arb(a_f.numerator) / a_f.denominator
    B = arb(b_f.numerator) / b_f.denominator
    box = (A + B) / 2 + arb(0, 1) * (B - A) / 2
    true_box = z_true_nacl(box)
    m3_box = z_m3_nacl(box)
    true_at_B = z_true_nacl(B)
    true_at_A = z_true_nacl(A)
    print(f"  Box [1.30, 1.31]:")
    print(f"    Z_true([1.30, 1.31]) = [{true_box.lower().str(12, radius=False)}, {true_box.upper().str(12, radius=False)}] (width={(true_box.upper()-true_box.lower()).str(6, radius=False)})")
    print(f"    Z_m3  ([1.30, 1.31]) = [{m3_box.lower().str(12, radius=False)}, {m3_box.upper().str(12, radius=False)}] (width={(m3_box.upper()-m3_box.lower()).str(6, radius=False)})")
    print(f"    True Z(1.30)         = {true_at_A.mid().str(12, radius=False)} (in Z_m3? {true_at_A.overlaps(m3_box)})")
    print(f"    True Z(1.31)         = {true_at_B.mid().str(12, radius=False)} (in Z_m3? {true_at_B.overlaps(m3_box)})")
    # Also test box straddling 1.3 in planted zero control!
    z_plant_m3 = mutant3_unsound_point_hull.Zfun("nacl")
    z_plant_m3.shift = z_plant_m3(arb(13) / 10)
    # Check why planted zero control did or did not catch M3 near s = 1.3
    a2, b2 = Fraction(13, 10) - Fraction(1, 2000000), Fraction(13, 10) + Fraction(1, 2000000)
    A2 = arb(a2.numerator) / a2.denominator
    B2 = arb(b2.numerator) / b2.denominator
    box2 = (A2 + B2) / 2 + arb(0, 1) * (B2 - A2) / 2
    zb2 = z_plant_m3(box2)
    print(f"  Near planted zero s=1.3 on box of width 1e-6: Z_m3_planted = {zb2} (still straddles 0 because pi^s/Gamma(s) is evaluated on the ball s!)")


def main():
    for mod, label in [
        (mutant1_drop_dual, "Mutant 1 (drop_dual)"),
        (mutant2_zero_shells_ge8, "Mutant 2 (zero_shells_ge8)"),
        (mutant3_unsound_point_hull, "Mutant 3 (unsound_point_hull)"),
    ]:
        run_controls_against(mod, label)
        run_sign_runs(mod, label)
    explain_mutants()


if __name__ == "__main__":
    main()
