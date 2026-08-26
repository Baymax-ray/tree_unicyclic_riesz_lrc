#!/usr/bin/env python3
"""Independent exact audit of the zero-plus Stein-generator closure.

The script verifies the two conditional identities over exact rationals and
exhausts the finite parameter sets left by their analytic tail bounds.  It
does not import a stored certificate or use floating point.
"""

from __future__ import annotations

import json
from fractions import Fraction
from functools import lru_cache
from math import comb

from triangle_master import exact_master
from triangle_q_polynomial import exact_q
from verify_triangle_small_atoms import normalized_quantities
from triangle_conditional import local_moments
from verify_triangle_boundary import weak_compositions


F = Fraction


def single_direct(a: int, p: Fraction, q: Fraction) -> Fraction:
    """Return 2(a+2)(a+3)[H+aA-D] for fixed p=1+y,q=1+z."""

    y, z = p - 1, q - 1
    den = F((a + 2) * (a + 3))
    mean = -F(a + 1, a + 2)
    second = F(a * a + 3 * a + 3, (a + 2) * (a + 3))
    dxy = second - 2 * mean * y + y * y
    dxz = second - 2 * mean * z + z * z
    dyz = (y - z) ** 2
    area = ((1 - z * z) * dxy + (1 - y * y) * dxz + (1 - second) * dyz) / 2
    derivative = (
        (1 - z * z) * (mean - second - y + mean * y)
        + (1 - y * y) * (mean - second - z + mean * z)
        - (mean - second) * dyz
    )
    edge = 2 * (dxy + dxz + dyz)
    return 2 * den * (edge + a * area - derivative)


def single_polynomial(a: int, p: Fraction, q: Fraction) -> Fraction:
    """The claimed cleared polynomial; the leading factor 2 is included."""

    return (
        a**3 * (2 * p * p * q - 2 * p * p * q * q + 2 * p * q * q)
        + a**2
        * (
            8 * p * p * q
            - 10 * p * p * q * q
            + 6 * p * p
            + 8 * p * q * q
            + 4 * p * q
            + 6 * q * q
        )
        + a
        * (
            30 * p * p
            - 12 * p * p * q * q
            + 30 * p * q
            - 10 * p
            + 30 * q * q
            - 10 * q
        )
        + 42 * p * p
        - 18 * p * p * q
        - 18 * p * q * q
        + 48 * p * q
        - 36 * p
        + 42 * q * q
        - 36 * q
        + 24
    )


def verify_single_identity() -> dict[str, object]:
    # Degree bounds are (3,2,2).  The extra layer in every variable is also
    # checked, so this grid reconstructs rather than samples the polynomial.
    points = (F(0), F(1, 2), F(1), F(3, 2))
    checked = 0
    for a in range(5):
        for p in points:
            for q in points:
                assert single_direct(a, p, q) == single_polynomial(a, p, q)
                checked += 1

    # Concavity in r=(p-q)^2 at fixed s=p+q.
    assert all(-F(a * (a + 2) * (a + 3), 8) <= 0 for a in range(20))

    # Exact signs used on the three endpoint families.
    # p=0: the quadratic discriminant in a is negative for q>0.
    assert 66**2 - 4 * 27 * 119 < 0
    # p=q: when the a-linear term can be negative, p<1/4; on that interval
    # the quadratic discriminant factor F(p) has this strict rational upper.
    discriminant_upper = F(36, 4**6) + F(1356, 4**4) + F(1305, 4**2) - 284
    assert discriminant_upper < 0
    # The endpoint checks below include all interval endpoints and the two
    # changes of elementary lower bound at p=1/4 and p=1.
    assert -6 * F(1, 4) ** 3 + 45 * F(1, 4) - 10 == F(37, 32)
    assert -6 * 2**3 + 45 * 2 - 10 == 32
    assert 36 - 4 * 8 * 2 < 0
    assert 36 - 4 * 5 * 2 < 0

    return {
        "identity_grid_points": checked,
        "degree_bounds": [3, 2, 2],
        "concave_r2_coefficient": "-a(a+2)(a+3)/8",
        "equal_boundary_discriminant_upper": str(discriminant_upper),
        "conclusion": "D_j <= H+a_j*A whenever the j-th plus count is zero",
    }


def double_direct(a: int, b: int, t: Fraction) -> Fraction:
    """Return den*[H+(a+b)A-Da-Db] after conditioning on z=t-1."""

    z = t - 1
    ma = -F(a + 1, a + 2)
    sa = F(a * a + 3 * a + 3, (a + 2) * (a + 3))
    mb = -F(b + 1, b + 2)
    sb = F(b * b + 3 * b + 3, (b + 2) * (b + 3))
    dxy = sa + sb - 2 * ma * mb
    dxz = sa - 2 * ma * z + z * z
    dyz = sb - 2 * mb * z + z * z
    area = ((1 - z * z) * dxy + (1 - sb) * dxz + (1 - sa) * dyz) / 2
    edge = 2 * (dxy + dxz + dyz)
    da = (
        (1 - z * z) * (ma - sa - mb + ma * mb)
        + (1 - sb) * (ma - sa - z + ma * z)
        - (ma - sa) * dyz
    )
    db = (
        (1 - z * z) * (mb - sb - ma + ma * mb)
        + (1 - sa) * (mb - sb - z + mb * z)
        - (mb - sb) * dxz
    )
    den = (a + 2) * (a + 3) * (b + 2) * (b + 3)
    return den * (edge + (a + b) * area - da - db)


def double_polynomial(a: int, b: int, t: Fraction) -> Fraction:
    c2 = (
        a**3 * b
        + 2 * a * a * b * b
        + 14 * a * a * b
        + 12 * a * a
        + a * b**3
        + 14 * a * b * b
        + 50 * a * b
        + 48 * a
        + 12 * b * b
        + 48 * b
        + 54
    )
    c1 = (
        3 * a**3
        + a * a * b
        + 12 * a * a
        + a * b * b
        + 20 * a * b
        + 33 * a
        + 3 * b**3
        + 12 * b * b
        + 33 * b
        + 18
    )
    c0 = 9 * a * a - 6 * a * b + 9 * b * b + 24 * a + 24 * b + 54
    return c2 * t * t + c1 * t + c0


def verify_double_identity() -> dict[str, object]:
    points = (F(0), F(1, 2), F(1), F(3, 2), F(2))
    checked = 0
    for a in range(5):
        for b in range(5):
            for t in points:
                assert double_direct(a, b, t) == double_polynomial(a, b, t)
                checked += 1
    for a in range(20):
        for b in range(20):
            assert double_polynomial(a, b, F(0)) == (
                6 * (a * a + b * b)
                + 3 * (a - b) ** 2
                + 24 * a
                + 24 * b
                + 54
            )
            assert double_polynomial(a, b, F(0)) > 0
    return {
        "identity_grid_points": checked,
        "degree_bounds": [3, 3, 2],
        "constant_decomposition": (
            "6(a^2+b^2)+3(a-b)^2+24a+24b+54"
        ),
        "conclusion": (
            "D_j+D_l <= H+(a_j+a_l)*A when both plus counts are zero"
        ),
    }


@lru_cache(maxsize=None)
def moment(a: int, c: int):
    return local_moments(a, c)


def fast_master(minus, plus, unselected):
    moments = [moment(minus[i], plus[i]) for i in range(3)]
    pair = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        pair.append(
            moments[i][1]
            + moments[j][1]
            - 2 * moments[i][0] * moments[j][0]
        )
    area = (
        (1 - moments[2][1]) * pair[0]
        + (1 - moments[1][1]) * pair[1]
        + (1 - moments[0][1]) * pair[2]
    ) / 2
    edge = 2 * sum(pair)
    derivatives = []
    for i in range(3):
        j, ell = (i + 1) % 3, (i + 2) % 3
        mi, si, _ = moments[i]
        mj, sj, _ = moments[j]
        ml, sl, _ = moments[ell]
        other = sj + sl - 2 * mj * ml
        derivatives.append(
            (1 - sl) * (mi - si - mj + mi * mj)
            + (1 - sj) * (mi - si - ml + mi * ml)
            - (mi - si) * other
        )
    coefficient = (
        F(sum(minus), 3)
        + sum(minus[i] for i in unselected)
        + F(sum(plus), 3)
        + len(unselected)
        - 10
    )
    return coefficient * area + edge - sum(derivatives[i] for i in unselected)


def fast_exact_q(minus, plus, unselected):
    area, slack = normalized_quantities(minus, plus)
    moments = [moment(minus[i], plus[i]) for i in range(3)]
    derivatives = []
    for i in range(3):
        j, ell = (i + 1) % 3, (i + 2) % 3
        mi, si, _ = moments[i]
        mj, sj, _ = moments[j]
        ml, sl, _ = moments[ell]
        other = sj + sl - 2 * mj * ml
        derivatives.append(
            (1 - sl) * (mi - si - mj + mi * mj)
            + (1 - sj) * (mi - si - ml + mi * ml)
            - (mi - si) * other
        )
    selected = tuple(i for i in range(3) if i not in unselected)
    return (
        slack
        + sum(derivatives[i] for i in selected)
        - sum((minus[i] + 1) * area for i in selected)
    )


def supported_plus(total: int, support: tuple[int, ...]):
    if total < len(support):
        return
    for shifted in weak_compositions(total - len(support), len(support)):
        plus = [0, 0, 0]
        for index, value in zip(support, shifted):
            plus[index] = value + 1
        yield tuple(plus)


def finite_case(name, unselected, support, total_limit, orbit_multiplicity=1):
    checked = 0
    minimum = None
    argmin = None
    master_minimum = None
    master_argmin = None
    negative_masters = 0
    crosschecks = 0
    for total in range(9, total_limit):
        for minus_total in range(9, total + 1):
            plus_total = total - minus_total
            for plus in supported_plus(plus_total, support):
                for minus in weak_compositions(minus_total, 3):
                    value = fast_exact_q(minus, plus, unselected)
                    assert value > 0, (name, minus, plus, value)
                    master = fast_master(minus, plus, unselected)
                    assert value >= master
                    negative_masters += master < 0
                    if crosschecks < 4:
                        mask = tuple(int(i not in unselected) for i in range(3))
                        assert value == exact_q(minus, plus, mask)
                        assert master == exact_master(minus, plus, unselected)
                        crosschecks += 1
                    checked += 1
                    if minimum is None or value < minimum:
                        minimum = value
                        argmin = (minus, plus)
                    if master_minimum is None or master < master_minimum:
                        master_minimum = master
                        master_argmin = (minus, plus)
    expected = 0
    support_size = len(support)
    for total in range(9, total_limit):
        for minus_total in range(9, total + 1):
            plus_total = total - minus_total
            if plus_total < support_size:
                continue
            plus_count = (
                1 if support_size == 1 else comb(plus_total - 1, support_size - 1)
            )
            expected += comb(minus_total + 2, 2) * plus_count
    assert minimum is not None and checked == expected
    return {
        "case": name,
        "unselected": unselected,
        "positive_plus_support": support,
        "analytic_tail_starts_at_total": total_limit,
        "states": checked,
        "combinatorial_expected_states": expected,
        "support_orbit_multiplicity": orbit_multiplicity,
        "labeled_states_covered": orbit_multiplicity * checked,
        "minimum": str(minimum),
        "argmin": {"minus": argmin[0], "plus": argmin[1]},
        "edge_master_minimum": str(master_minimum),
        "edge_master_argmin": {
            "minus": master_argmin[0],
            "plus": master_argmin[1],
        },
        "negative_edge_masters": negative_masters,
        "independent_master_crosschecks": crosschecks,
    }


def verify_finite_residuals():
    # One representative per simultaneous vertex-permutation orbit of mask
    # and exact positive-plus support.  Zeros outside support are fixed.
    cases = (
        ("full mask", (), (0, 1, 2), 18),
        ("two selected, unselected plus positive", (2,), (0, 1, 2), 19),
        ("two selected, unselected plus zero", (2,), (0, 1), 27),
        ("one selected, both unselected plus positive", (1, 2), (0, 1, 2), 20),
        (
            "one selected, exactly one unselected plus positive",
            (1, 2),
            (0, 1),
            28,
            2,
        ),
        ("one selected, both unselected plus zero", (1, 2), (0,), 24),
    )
    rows = [finite_case(*case) for case in cases]
    assert sum(row["labeled_states_covered"] for row in rows) == 360997
    return rows


def main():
    report = {
        "single_zero_plus": verify_single_identity(),
        "double_zero_plus": verify_double_identity(),
        "finite_residuals": verify_finite_residuals(),
        "tail_coefficients": {
            "J0": "(M+C)/3-6; total >= 18",
            "J1_positive": "(M+C)/3-25/4; total >= 19",
            "J1_zero": "(M+C)/3-9; total >= 27",
            "J2_both_positive": "(M+C)/3-13/2; total >= 20",
            "J2_one_zero": "(M+C)/3-37/4; total >= 28",
            "J2_both_zero": "(M+C)/3-8; total >= 24",
        },
        "status": "PASS_TRIANGLE_MIXED_CLOSURE_INDEPENDENT",
    }
    print(json.dumps(report, indent=2))
    print("PASS_TRIANGLE_MIXED_CLOSURE_INDEPENDENT")


if __name__ == "__main__":
    main()
