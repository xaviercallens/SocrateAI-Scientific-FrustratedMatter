"""Track E controls. Exit code 0 only if every control gives its expected outcome."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from sign_real_axis import Zfun, certify
ok = True
def line(name, cond, text):
    global ok; ok &= bool(cond); print(("PASS  " if cond else "FAIL  ") + name + ": " + text)
half = arb(1) / 2
# 1. positive controls: Madelung constants (BGMWZ13 values as quoted in article 1 and arXiv:2202.01392)
for cr, ref, fac in [("nacl", "1.7475645946331822", arb(1)), ("cscl", "1.76267477307099", arb(3).sqrt()), ("zns", "1.63805505338879", arb(3).sqrt())]:
    v = -fac * Zfun(cr)(half); gap = abs(v - arb(ref)).upper()
    line(f"Madelung {cr}", gap < arb("1e-9"), f"-c Z(1/2) = {v.str(18)}  reference {ref}  gap <= {gap.str(3)}")
# 2. the continuation against the definition where the series converges absolutely: direct sum at s = 2.4 over |x|^2 <= 4000
import itertools
from sign_real_axis import charge
for cr in ("nacl", "cscl", "zns"):
    P, q = charge(cr); R = 64
    z = Zfun(cr)(arb(12) / 5)   # inside the range [1/2, 5/2] where the tail bounds are proved
    tot24 = 0.0
    for x in itertools.product(range(-R, R + 1), repeat=3):
        n = x[0] ** 2 + x[1] ** 2 + x[2] ** 2
        if 0 < n <= 4000:
            c = q(x)
            if c: tot24 += c * n ** -2.4
    gap = abs(float(z.mid()) - tot24)
    line(f"definition {cr}", gap < 5e-3, f"theta formula at 2.4: {float(z.mid()):.9f}   direct sum |x|^2 <= 4000: {tot24:.9f}   gap {gap:.2e} (direct tail ~ 4e-3)")
# 3. negative control of the series: c_2 -> -c_2 must give a different value
z0 = Zfun("nacl")(arb(12) / 5); z1 = Zfun("nacl", "flip2")(arb(12) / 5)
line("flip c_2", abs(float(z0.mid()) - float(z1.mid())) > 1e-3, f"Z = {float(z0.mid()):.9f}, with c_2 flipped in the first sum only: {float(z1.mid()):.9f}")
# 4. mutant of the assembly: the -1/s term dropped must break the Madelung value
v = -Zfun("nacl", "drop_pole")(half)
line("mutant drop_pole", abs(v - arb("1.7475645946331822")).lower() > arb("1e-3"), f"-Z(1/2) without the pole term = {v.str(12)} (must differ from 1.7475...)")
# 5. planted zero: g = Z - Z(1.3) vanishes at 1.3; the tool must NOT certify g < 0 on [1.2, 1.4]
Z = Zfun("nacl"); Z.shift = Z(arb(13) / 10); done, bad, st = certify(Z, "1.2", "1.4")
pos = sum(1 for b in bad if b[2].startswith("CERTIFIED POSITIVE")); und = [b for b in bad if not b[2].startswith("CERTIFIED POSITIVE")]
line("planted zero", pos > 0 and len(und) > 0 and all(1.2999 < b[0] and b[1] < 1.3001 for b in und), f"{done} boxes certified negative, {pos} certified positive, {len(und)} undecided at width 1e-6" + (f", all inside [{min(b[0] for b in und):.7f}, {max(b[1] for b in und):.7f}]" if und else ""))
# 6. and it must certify where the planted function is negative: [1.31, 1.4]  (Z decreasing there)
done, bad, st = certify(Z, "1.31", "1.4")
line("planted, away from the zero", len(bad) == 0, f"{done} boxes certified, {len(bad)} undecided")
print("CONTROLS", "AS EXPECTED" if ok else "UNEXPECTED"); sys.exit(0 if ok else 1)
