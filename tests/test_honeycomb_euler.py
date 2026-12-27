"""Track Q (prereg/Q_honeycomb_euler_quarantine.md): charged honeycomb sum = 3 (3^(1-s) - 1) zeta(s) L(s, chi_-3).

Exact shell identities, certified Arb enclosures, and controls that must fail. Needs python-flint (installed by CI)."""

from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "Q_honeycomb_euler"))

from flint import arb  # noqa: E402

import honeycomb_euler_check as hc  # noqa: E402

hc.set_precision(hc.PREC)


def test_first_shells_by_hand() -> None:
    # 3 opposite neighbours at 1, 6 like at sqrt3, 3 opposite at 2, 6 opposite at sqrt7, 6 like at 3
    cnt = hc.shell_counts(9)
    c = {n: cnt[n][0] - cnt[n][1] for n in range(1, 10)}
    assert (c[1], c[3], c[4], c[7], c[9]) == (-3, 6, -3, -6, 6)
    assert all(c[n] == 0 for n in (2, 5, 6, 8))
    assert cnt[0] == [1, 0, 0]


def test_shell_identity_exact() -> None:
    ex = hc.exact_checks(3000)
    assert ex["(S) mismatches"] == 0
    assert ex["(S') mismatches"] == 0
    assert ex["C instead of B: mismatches (must be 0)"] == 0
    assert ex["r(n) <= 2(2 isqrt(4n/3)+1) <= 7n violations"] == 0


def test_exact_mutants_are_refused() -> None:
    ex = hc.exact_checks(100)
    wrong = ex["K6 mutant 3^(-s) form: mismatches, first (must be > 0 below 100)"]
    unch = ex["K6 mutant uncharged count: mismatches, first (must be > 0 below 100)"]
    assert wrong[0] > 0 and wrong[1][0] == 3
    assert unch[0] > 0 and unch[1][0] == 1


def test_certified_agreement_and_negative_controls() -> None:
    for s in (arb(2), arb(5) / 2, arb(3)):
        lhs = hc.ewald(s, hc.CHARGED)
        rhs = hc.product_side(s, "charged")
        assert lhs.overlaps(rhs) and (lhs - rhs).contains(0)
        assert float(lhs.rad()) < 1e-60 and float(rhs.rad()) < 1e-60
        assert not lhs.overlaps(hc.product_side(s, "wrong 3^(-s)"))
        unch = hc.ewald(s, hc.UNCHARGED)
        assert not unch.overlaps(rhs)
        assert unch.overlaps(hc.product_side(s, "uncharged"))


def test_machinery_on_the_triangular_lattice() -> None:
    s = arb(2)
    assert hc.ewald(s, hc.FULL).overlaps(hc.product_side(s, "full"))
    assert hc.L_chi3(s).overlaps(hc.L_chi3_hurwitz(s))


def test_tail_bound_is_needed() -> None:
    s = arb(2)
    ref = hc.ewald(s, hc.CHARGED)
    assert hc.ewald(s, hc.CHARGED, n_direct=8, m_recip=20, with_tail=True).contains(ref)
    assert not hc.ewald(s, hc.CHARGED, n_direct=8, m_recip=20, with_tail=False).overlaps(ref)


def test_value_at_one_pole_cancels() -> None:
    m1 = hc.ewald(arb(1), hc.CHARGED)
    assert m1.overlaps(hc.value_at_one()) and float(m1.rad()) < 1e-60
    assert abs(float(m1.mid()) + 1.9926622707261164) < 1e-15


def test_verifier_digits() -> None:
    for t, v in hc.VERIFIER_32.items():
        assert float(abs(hc.ewald(hc.parse_s(t), hc.CHARGED) - arb(v)).upper()) < 1e-31


def test_script_exit_code() -> None:
    assert hc.main(["--nmax-exact", "300", "--skip-mpmath"]) == 0
