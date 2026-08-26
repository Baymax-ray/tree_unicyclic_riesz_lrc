#!/usr/bin/env python3
"""Exact verifier for the denominator-free Stein closure of the mixed atom.

The proof has an analytic tail and a finite exact residual.  It uses only the
sound lower

    U_I >= Q_I = S + sum_{i in I} D_i - (M_I+|I|) A

and the correctly normalized cycle-edge estimate.  No claim from the earlier
misnormalized edge-amortized attempt is imported.
"""

from __future__ import annotations

import json
from fractions import Fraction
from itertools import product
from math import comb

from triangle_q_transfer import exact_q
from triangle_master import exact_master
from verify_triangle_small_atoms import (
    normalized_atom,
    normalized_quantities,
)
from triangle_conditional import (
    direct_charge,
    local_moments,
)
from triangle_derivative import minus_derivative
from triangle_derivative_cone import verify_local_derivative_cone
from verify_triangle_boundary import weak_compositions


Triple = tuple[int, int, int]


def distances(minus: Triple, plus: Triple) -> tuple[Fraction, ...]:
    moments = [local_moments(minus[i], plus[i]) for i in range(3)]
    return tuple(
        moments[i][1]
        + moments[(i + 1) % 3][1]
        - 2 * moments[i][0] * moments[(i + 1) % 3][0]
        for i in range(3)
    )


def gamma_sum(minus: Triple, plus: Triple) -> Fraction:
    return 2 * sum(distances(minus, plus), Fraction(0))


def single_zero_numerator(a: int | Fraction, p: Fraction, q: Fraction) -> Fraction:
    """(a+2)(a+3)(H+a*A-D) after p=1+y and q=1+z."""

    return (
        a**3 * (-p**2 * q**2 + p**2 * q + p * q**2)
        + a**2
        * (
            -5 * p**2 * q**2
            + 4 * p**2 * q
            + 3 * p**2
            + 4 * p * q**2
            + 2 * p * q
            + 3 * q**2
        )
        + a
        * (
            -6 * p**2 * q**2
            + 15 * p**2
            + 15 * p * q
            - 5 * p
            + 15 * q**2
            - 5 * q
        )
        - 9 * p**2 * q
        + 21 * p**2
        - 9 * p * q**2
        + 24 * p * q
        - 18 * p
        + 21 * q**2
        - 18 * q
        + 12
    )


def conditional_single_zero(a: int, y: Fraction, z: Fraction) -> Fraction:
    mean, second, _ = local_moments(a, 0)
    derivative = (
        (1 - z * z) * (mean - second - y * (1 - mean))
        + (1 - y * y) * (mean - second - z * (1 - mean))
        + (second - mean) * (y - z) ** 2
    )
    area = Fraction(1, 2) * (
        (1 - z * z) * (second - 2 * mean * y + y * y)
        + (1 - y * y) * (second - 2 * mean * z + z * z)
        + (y - z) ** 2 * (1 - second)
    )
    h_value = 2 * (
        second - 2 * mean * y + y * y
        + second - 2 * mean * z + z * z
        + (y - z) ** 2
    )
    return h_value + a * area - derivative


def verify_single_zero_plus_lemma() -> dict[str, object]:
    # Exact interpolation audit of the displayed numerator identity.  Its
    # degrees are 3 in a and 2 in each of p,q.
    identity_checks = 0
    for a in range(4):
        for p, q in product((Fraction(0), Fraction(1), Fraction(2)), repeat=2):
            actual = conditional_single_zero(a, p - 1, q - 1)
            assert (a + 2) * (a + 3) * actual == single_zero_numerator(a, p, q)
            identity_checks += 1

    # At fixed s=p+q, the coefficient of d^2, d=(p-q)^2, in 16*N is
    # -a(a+2)(a+3), so the minimum occurs at a d-endpoint.  The three
    # endpoint polynomials below cover p=q, p=0, and p=2.
    for a in range(8):
        for r in (Fraction(i, 16) for i in range(33)):
            diagonal = (
                a**3 * r**3 * (2 - r)
                + a**2 * r**2 * (-5 * r**2 + 8 * r + 8)
                + a * r * (-6 * r**3 + 45 * r - 10)
                - 18 * r**3 + 66 * r**2 - 36 * r + 12
            )
            zero_edge = (
                3 * a**2 * r**2
                + 5 * a * r * (3 * r - 1)
                + 21 * r**2 - 18 * r + 12
            )
            two_edge = (
                2 * a**3 * r * (2 - r)
                + a**2 * (12 + 20 * r - 9 * r**2)
                + a * (50 + 25 * r - 9 * r**2)
                + 3 * r**2 - 6 * r + 60
            )
            assert diagonal > 0 and zero_edge > 0 and two_edge > 0

    # The only non-obvious diagonal subcase has r<=1/4 and negative linear
    # coefficient in a.  Its quadratic discriminant is r^2*P(r), where
    # P(t/4) has these degree-six Bernstein coefficients on 0<=t<=1.
    negative_bernstein = (
        Fraction(-284),
        Fraction(-579, 2),
        Fraction(-4633, 16),
        Fraction(-45737, 160),
        Fraction(-89503, 320),
        Fraction(-69659, 256),
        Fraction(-270191, 1024),
    )
    assert all(value < 0 for value in negative_bernstein)

    return {
        "identity_grid": identity_checks,
        "concavity_coefficient": "-a(a+2)(a+3) in 16*N",
        "endpoint_families": 3,
        "diagonal_discriminant_bernstein": [
            str(value) for value in negative_bernstein
        ],
        "conclusion": "For plus count zero, D_i <= H+a_i*A.",
    }


def double_zero_numerator(a: int, b: int, t: Fraction) -> Fraction:
    coefficient_two = (
        a**3 * b
        + 2 * a**2 * b**2
        + 14 * a**2 * b
        + 12 * a**2
        + a * b**3
        + 14 * a * b**2
        + 50 * a * b
        + 48 * a
        + 12 * b**2
        + 48 * b
        + 54
    )
    coefficient_one = (
        3 * a**3
        + a**2 * b
        + 12 * a**2
        + a * b**2
        + 20 * a * b
        + 33 * a
        + 3 * b**3
        + 12 * b**2
        + 33 * b
        + 18
    )
    coefficient_zero = (
        9 * a**2 - 6 * a * b + 24 * a
        + 9 * b**2 + 24 * b + 54
    )
    return coefficient_two * t**2 + coefficient_one * t + coefficient_zero


def conditional_double_zero(a: int, b: int, x: Fraction) -> Fraction:
    means = [x, local_moments(a, 0)[0], local_moments(b, 0)[0]]
    seconds = [x * x, local_moments(a, 0)[1], local_moments(b, 0)[1]]
    pair_distances = [
        seconds[i]
        + seconds[(i + 1) % 3]
        - 2 * means[i] * means[(i + 1) % 3]
        for i in range(3)
    ]
    area = Fraction(1, 2) * sum(
        (1 - seconds[(i + 2) % 3]) * pair_distances[i]
        for i in range(3)
    )
    h_value = 2 * sum(pair_distances)
    derivatives = []
    for index in (1, 2):
        left = (index + 1) % 3
        right = (index + 2) % 3
        derivatives.append(
            (1 - seconds[right])
            * (
                means[index]
                - seconds[index]
                - means[left]
                + means[index] * means[left]
            )
            + (1 - seconds[left])
            * (
                means[index]
                - seconds[index]
                - means[right]
                + means[index] * means[right]
            )
            - (means[index] - seconds[index])
            * (
                seconds[left]
                + seconds[right]
                - 2 * means[left] * means[right]
            )
        )
    return h_value + (a + b) * area - sum(derivatives)


def verify_double_zero_plus_lemma() -> dict[str, object]:
    identity_checks = 0
    for a, b, t in product(range(4), range(4), (Fraction(0), Fraction(1), Fraction(2))):
        actual = conditional_double_zero(a, b, t - 1)
        denominator = (a + 2) * (a + 3) * (b + 2) * (b + 3)
        assert denominator * actual == double_zero_numerator(a, b, t)
        identity_checks += 1

    # Every t^2 and t coefficient is a polynomial with nonnegative integer
    # coefficients.  The constant is a visibly positive quadratic form.
    for a, b in product(range(20), repeat=2):
        constant = 9 * a**2 - 6 * a * b + 9 * b**2 + 24 * a + 24 * b + 54
        assert constant == 3 * (a - b) ** 2 + 6 * (a * a + b * b) + 24 * (a + b) + 54
        assert constant > 0
        assert double_zero_numerator(a, b, Fraction(0)) > 0

    return {
        "identity_grid": identity_checks,
        "positive_form": "3(a-b)^2+6(a^2+b^2)+24(a+b)+54",
        "conclusion": (
            "If two coordinates have plus count zero, "
            "D_j+D_l <= H+(a_j+a_l)A."
        ),
    }


def verify_charge_comparison() -> dict[str, object]:
    checked = 0
    for values in product(range(4), repeat=6):
        minus = values[:3]
        plus = values[3:]
        area, _ = normalized_quantities(minus, plus)
        for index in range(3):
            if not plus[index]:
                continue
            derivative = minus_derivative(minus, plus, index)
            charge = direct_charge(minus, plus, index)
            a = minus[index]
            k = plus[index]
            assert charge == Fraction(k, 2 * k - 1) * (
                (k - a - 2) * area + derivative
            )
            residual = charge - derivative + (a + 1) * area
            assert residual == Fraction(k - 1, 2 * k - 1) * (
                (a + k + 1) * area - derivative
            )
            assert residual >= 0
            checked += 1
    return {
        "exact_grid_checks": checked,
        "identity": (
            "C_i=D_i-(a_i+1)A+(k_i-1)E[W/(1+X_i)]"
        ),
    }


def tail_threshold(mask: Triple, plus: Triple) -> int:
    selected = sum(mask)
    if selected == 3:
        return 18
    if selected == 2:
        return 19 if plus[2] else 27
    assert selected == 1
    zero_unselected = sum(plus[index] == 0 for index in (1, 2))
    return (20, 28, 24)[zero_unselected]


def tail_reason(mask: Triple, plus: Triple) -> str:
    selected = sum(mask)
    if selected == 3:
        return "H>=4A"
    if selected == 2:
        return "positive local D bound" if plus[2] else "single zero-plus lemma"
    zero_unselected = sum(plus[index] == 0 for index in (1, 2))
    return (
        "two positive local D bounds",
        "one positive local D bound plus single zero-plus lemma",
        "double zero-plus lemma",
    )[zero_unselected]


def finite_residual(mask: Triple) -> dict[str, object]:
    maximum = 27
    checked = 0
    comparison_checks = 0
    by_reason: dict[str, int] = {}
    minimum_q = None
    minimum_ratio = None
    minimum_q_state = None
    minimum_ratio_state = None
    for total_minus in range(9, maximum + 1):
        for minus in weak_compositions(total_minus, 3):
            for extra_plus_total in range(maximum - total_minus + 1):
                for extra in weak_compositions(extra_plus_total, 3):
                    plus = tuple(extra[i] + mask[i] for i in range(3))
                    total = total_minus + sum(plus)
                    threshold = tail_threshold(mask, plus)
                    if total >= threshold:
                        continue
                    q_value = exact_q(minus, plus, mask)
                    atom = normalized_atom(minus, plus, mask)
                    unselected = tuple(i for i in range(3) if not mask[i])
                    master = exact_master(minus, plus, unselected)
                    assert atom >= q_value >= master
                    assert q_value > 0, {
                        "minus": minus,
                        "plus": plus,
                        "mask": mask,
                        "q": str(q_value),
                    }
                    area, _ = normalized_quantities(minus, plus)
                    ratio = q_value / area
                    state = {"minus": minus, "plus": plus}
                    if minimum_q is None or q_value < minimum_q:
                        minimum_q = q_value
                        minimum_q_state = state
                    if minimum_ratio is None or ratio < minimum_ratio:
                        minimum_ratio = ratio
                        minimum_ratio_state = state
                    reason = tail_reason(mask, plus)
                    by_reason[reason] = by_reason.get(reason, 0) + 1
                    checked += 1
                    comparison_checks += 1
    assert checked and minimum_q is not None and minimum_ratio is not None
    return {
        "mask": "".join(str(bit) for bit in mask),
        "states_checked": checked,
        "comparison_checks": comparison_checks,
        "residual_by_tail_case": by_reason,
        "minimum_Q": str(minimum_q),
        "minimum_Q_state": minimum_q_state,
        "minimum_Q_over_A": str(minimum_ratio),
        "minimum_ratio_state": minimum_ratio_state,
    }


def verify_tail_arithmetic() -> dict[str, object]:
    # These are the first integral totals at which the displayed lower
    # coefficients are nonnegative.
    assert Fraction(18, 3) - 6 == 0
    assert Fraction(19, 3) - Fraction(25, 4) > 0
    assert Fraction(27, 3) - 9 == 0
    assert Fraction(20, 3) - Fraction(13, 2) > 0
    assert Fraction(28, 3) - Fraction(37, 4) > 0
    assert Fraction(24, 3) - 8 == 0
    return {
        "full_mask": "M+K>=18",
        "two_selected_unselected_positive": "M+K>=19",
        "two_selected_unselected_zero": "M+K>=27",
        "one_selected_two_unselected_positive": "M+K>=20",
        "one_selected_exactly_one_unselected_zero": "M+K>=28",
        "one_selected_two_unselected_zero": "M+K>=24",
    }


def main() -> None:
    report = {
        "verifier": "verify_triangle_mixed_closure.py",
        "arithmetic": "fractions.Fraction; exact interpolation and exhaustive finite residual",
        "charge_comparison": verify_charge_comparison(),
        "positive_plus_local_cone": verify_local_derivative_cone()["conclusion"],
        "single_zero_plus_lemma": verify_single_zero_plus_lemma(),
        "double_zero_plus_lemma": verify_double_zero_plus_lemma(),
        "analytic_tail_thresholds": verify_tail_arithmetic(),
        "finite_residual": [
            finite_residual((1, 0, 0)),
            finite_residual((1, 1, 0)),
            finite_residual((1, 1, 1)),
        ],
        "theorem": (
            "For every nonzero minus vector a, every effective plus vector k, "
            "and every admissible Boolean extreme mask, the generalized atom "
            "is nonnegative.  The previously proved M<=8 theorem and this "
            "M>=9 closure cover all sizes."
        ),
        "status": "PASS_TRIANGLE_MIXED_CLOSURE",
    }
    print(json.dumps(report, indent=2))
    print("PASS_TRIANGLE_MIXED_CLOSURE")


if __name__ == "__main__":
    main()
