#!/usr/bin/env python3
"""Exact regression checks for the rooted-tree message-cone theorem.

The symbolic proof is in the accompanying manuscript. This script
independently checks:

* the beta-moment formulas for the two endpoint functionals;
* the displayed numerator regroupings and low-shell compensation identity;
* the four-extreme-type cone for a configurable box of multiplicities;
* the residual induction and root-slack identity on every rooted tree through
  a configurable size.

These finite checks audit the proof; they are not a substitute for its
unbounded sign argument.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from math import factorial
from pathlib import Path

from tree_message_core import (
    evaluate_at_half,
    next_level,
    root_polynomial,
    subtree_message,
)


Poly = tuple[int, ...]
ZERO: Poly = (0,)
ONE: Poly = (1,)


def trim(values: list[int] | tuple[int, ...]) -> Poly:
    out = list(values)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out) if out else ZERO


def add(left: Poly, right: Poly) -> Poly:
    out = [0] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] += value
    for index, value in enumerate(right):
        out[index] += value
    return trim(out)


def scale(poly: Poly, scalar: int) -> Poly:
    return trim([scalar * value for value in poly])


def multiply(left: Poly, right: Poly) -> Poly:
    if left == ZERO or right == ZERO:
        return ZERO
    out = [0] * (len(left) + len(right) - 1)
    for left_degree, left_value in enumerate(left):
        for right_degree, right_value in enumerate(right):
            out[left_degree + right_degree] += left_value * right_value
    return trim(out)


def power(poly: Poly, exponent: int) -> Poly:
    result = ONE
    for _ in range(exponent):
        result = multiply(result, poly)
    return result


def shift(poly: Poly, exponent: int) -> Poly:
    return (0,) * exponent + poly if poly != ZERO else ZERO


def derivative(poly: Poly) -> Poly:
    if len(poly) == 1:
        return ZERO
    return trim([degree * value for degree, value in enumerate(poly)][1:])


def arcsine_moment(exponent: int) -> Fraction:
    """Return E[t**exponent] for Beta(1/2,1/2)."""

    numerator = 1
    for value in range(1, 2 * exponent, 2):
        numerator *= value
    return Fraction(numerator, (1 << exponent) * factorial(exponent))


def integrate(poly: Poly) -> Fraction:
    return sum(
        (
            Fraction(coefficient) * arcsine_moment(degree)
            for degree, coefficient in enumerate(poly)
        ),
        Fraction(0),
    )


def beta_moment(r: int, a: int) -> Fraction:
    """Return I_{r,a}=E[t**r (1-t)**a] exactly."""

    odd_r = 1
    for value in range(1, 2 * r, 2):
        odd_r *= value
    odd_a = 1
    for value in range(1, 2 * a, 2):
        odd_a *= value
    return Fraction(odd_r * odd_a, (1 << (r + a)) * factorial(r + a))


def monomial_endpoint_values(
    *,
    a_count: int,
    c_count: int,
    u_count: int,
    j: int,
) -> tuple[Fraction, Fraction]:
    """Return (U_r,V_r) for one monomial in the beta expansion."""

    r = c_count + j
    k = a_count + c_count + u_count
    g = multiply(shift(ONE, r), power((1, -1), a_count))
    q = add(scale(g, k), multiply((-1, 2), derivative(g)))
    if c_count:
        correction = multiply(
            shift(ONE, r - 1),
            power((1, -1), a_count + 1),
        )
        q = add(q, scale(correction, c_count))

    plus = integrate(multiply(power((1, -1), 2), q))
    minus = (
        2 * integrate(multiply((0, 1, -1), q))
        - integrate(multiply((-1, 2), g))
    )
    return plus, minus


def claimed_endpoint_values(
    *,
    a_count: int,
    c_count: int,
    u_count: int,
    j: int,
) -> tuple[Fraction, Fraction]:
    """Return the closed beta formulas from the proof."""

    a = a_count
    c = c_count
    u = u_count
    r = c + j
    k = a + c + u

    if r == 0:
        plus_ratio = Fraction(k) + Fraction(2 * a * (a + 1), 2 * a + 3)
        plus = beta_moment(0, a + 2) * plus_ratio
    else:
        plus_ratio = (
            Fraction(k + 2 * r)
            - Fraction(2 * r * (r + a + 2) - c * (2 * a + 5), 2 * r - 1)
            - Fraction(2 * a * (r - a - 1), 2 * a + 3)
        )
        plus = beta_moment(r, a + 2) * plus_ratio

    n_minus_zero = (
        4 * a * a * r
        + 4 * a * r * r
        - 8 * a * r
        + 6 * a * a
        + 2 * r * r
        + 3 * a
        - 5 * r
        + c * (4 * a * a + 8 * a + 3)
    )
    n_minus = (
        n_minus_zero
        + (k - a - r) * (2 * r + 1) * (2 * a + 1)
    )
    minus = beta_moment(r, a) * Fraction(
        n_minus,
        2 * (r + a + 1) * (r + a + 2),
    )
    return plus, minus


def check_beta_formulas(max_parameter: int) -> int:
    checks = 0
    for a_count in range(max_parameter + 1):
        for c_count in range(max_parameter + 1):
            for u_count in range(max_parameter + 1):
                if a_count + c_count + u_count == 0:
                    continue
                for j in range(u_count + 1):
                    direct = monomial_endpoint_values(
                        a_count=a_count,
                        c_count=c_count,
                        u_count=u_count,
                        j=j,
                    )
                    claimed = claimed_endpoint_values(
                        a_count=a_count,
                        c_count=c_count,
                        u_count=u_count,
                        j=j,
                    )
                    assert direct == claimed, (
                        a_count,
                        c_count,
                        u_count,
                        j,
                        direct,
                        claimed,
                    )
                    a, c, u = a_count, c_count, u_count
                    r = c + j
                    n_minus = (
                        (4 * r + 4 * c + 6) * a * a
                        + (4 * (r - 1) ** 2 + 8 * c - 1) * a
                        + r * (2 * r - 5) + 3 * c
                        + (u - j) * (2 * r + 1) * (2 * a + 1)
                    )
                    assert direct[1] == beta_moment(r, a) * Fraction(
                        n_minus, 2 * (r + a + 1) * (r + a + 2)
                    )
                    if r:
                        n_plus = (
                            4 * (r + c - 1) * a * a
                            + (4 * (r - 1) ** 2 + 16 * c - 9) * a
                            + 3 * r * (4 * r - 7) + 15 * c
                            + (u - j) * (2 * r - 1) * (2 * a + 3)
                        )
                        assert direct[0] == beta_moment(r, a + 2) * Fraction(
                            n_plus, (2 * r - 1) * (2 * a + 3)
                        )
                    if c or r == 0 or r >= 2:
                        assert direct[0] >= 0
                    if c or a or r == 0 or r >= 3 or u >= 3:
                        assert direct[1] >= 0
                    checks += 1
    return checks


def check_shell_compensation(max_parameter: int) -> int:
    checks = 0
    for a in range(max_parameter + 1):
        for u in range(1, max_parameter + 1):
            u0 = monomial_endpoint_values(a_count=a, c_count=0, u_count=u, j=0)[0]
            u1 = monomial_endpoint_values(a_count=a, c_count=0, u_count=u, j=1)[0]
            numerator = (
                4 * a**3 + (17 + 2 * u) * a * a
                + (2 * u * (u - 1) + 15) * a + 3 * u * (u - 1)
            )
            paired = beta_moment(0, a + 2) * Fraction(numerator, (a + 3) * (2 * a + 3))
            assert u0 + 2 * u * u1 == paired and paired >= 0
            checks += 1
    for u, expected in (
        (1, (Fraction(1, 4), Fraction(-1, 8))),
        (2, (Fraction(1, 2), Fraction(0), Fraction(-1, 32))),
    ):
        values = tuple(
            monomial_endpoint_values(a_count=0, c_count=0, u_count=u, j=j)[1]
            for j in range(u + 1)
        )
        assert values == expected
        for leaves in range(u + 1):
            coefficients = multiply(power((1, 2), leaves), power((1, 1), u - leaves))
            assert coefficients[1] <= 2 * u
            if u == 2:
                assert coefficients[2] <= 4
            assert sum(value * coefficient for value, coefficient in zip(values, coefficients)) >= 0
    return checks


def extreme_cone_values(
    leaf_count: int,
    a_count: int,
    b_count: int,
    c_count: int,
) -> tuple[Fraction, Fraction]:
    """Return the two endpoint functionals for one L/A/B/C multiset."""

    h = ONE
    h = multiply(h, power((1, 2), leaf_count))
    h = multiply(h, power((1, -1), a_count))
    h = multiply(h, power((1, 1), b_count))
    h = shift(h, c_count)

    k = leaf_count + a_count + b_count + c_count
    q = add(scale(h, k), multiply((-1, 2), derivative(h)))
    if c_count:
        without_c = ONE
        without_c = multiply(without_c, power((1, 2), leaf_count))
        without_c = multiply(without_c, power((1, -1), a_count + 1))
        without_c = multiply(without_c, power((1, 1), b_count))
        without_c = shift(without_c, c_count - 1)
        q = add(q, scale(without_c, c_count))

    kappa_plus = 4 * integrate(multiply(power((1, -1), 2), q))
    kappa_minus = 2 * (
        2 * integrate(multiply((0, 1, -1), q))
        - integrate(multiply((-1, 2), h))
    )
    return kappa_plus, kappa_minus


def check_extreme_cone(max_count: int) -> tuple[int, Fraction, Fraction]:
    checks = 0
    minimum_plus: Fraction | None = None
    minimum_minus: Fraction | None = None
    for leaf_count in range(max_count + 1):
        for a_count in range(max_count + 1):
            for b_count in range(max_count + 1):
                for c_count in range(max_count + 1):
                    if leaf_count + a_count + b_count + c_count == 0:
                        continue
                    plus, minus = extreme_cone_values(
                        leaf_count,
                        a_count,
                        b_count,
                        c_count,
                    )
                    assert plus >= 0, (
                        leaf_count,
                        a_count,
                        b_count,
                        c_count,
                        plus,
                    )
                    assert minus >= 0, (
                        leaf_count,
                        a_count,
                        b_count,
                        c_count,
                        minus,
                    )
                    minimum_plus = (
                        plus if minimum_plus is None else min(minimum_plus, plus)
                    )
                    minimum_minus = (
                        minus if minimum_minus is None else min(minimum_minus, minus)
                    )
                    checks += 1
    assert minimum_plus is not None and minimum_minus is not None
    return checks, minimum_plus, minimum_minus


def check_actual_trees(max_m: int) -> tuple[int, Fraction, Fraction]:
    trees = {()}
    total = 0
    minimum_kappa: Fraction | None = None
    minimum_eta: Fraction | None = None

    for size in range(1, max_m + 1):
        for tree in trees:
            x_poly, y_poly = subtree_message(tree)
            a_value, c_value = evaluate_at_half(x_poly)
            y_value, y_derivative = evaluate_at_half(y_poly)
            b_value = 2 * y_value
            d_value = 2 * y_derivative

            residuals: dict[int, tuple[Fraction, Fraction]] = {}
            for endpoint in (-1, 1):
                h_value = a_value + endpoint * b_value
                r_value = c_value + endpoint * d_value
                kappa = (
                    (size - 1) * h_value
                    - r_value
                    - 2 * endpoint * b_value
                )
                eta = (
                    size * h_value
                    - r_value
                    - (1 + endpoint) * b_value
                )
                residuals[endpoint] = (kappa, eta)
                assert kappa >= 0, (size, tree, endpoint, kappa)
                if size > 1:
                    assert eta >= 0, (size, tree, endpoint, eta)
                    minimum_kappa = (
                        kappa if minimum_kappa is None else min(minimum_kappa, kappa)
                    )
                    minimum_eta = (
                        eta if minimum_eta is None else min(minimum_eta, eta)
                    )

            a_root, r_root = evaluate_at_half(root_polynomial(tree))
            slack = size * a_root - r_root
            eta_minus = residuals[-1][1]
            eta_plus = residuals[1][1]
            assert slack == (3 * eta_minus + eta_plus) / 4, (
                size,
                tree,
                slack,
                eta_minus,
                eta_plus,
            )
            assert slack >= 0
            total += 1
        if size < max_m:
            trees = next_level(trees)

    assert minimum_kappa is not None and minimum_eta is not None
    return total, minimum_kappa, minimum_eta


def fraction_text(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-count", type=int, default=10)
    parser.add_argument("--max-parameter", type=int, default=12)
    parser.add_argument("--max-m", type=int, default=12)
    parser.add_argument("--output", type=Path)
    return parser.parse_args()


def main() -> None:
    if not __debug__:
        raise SystemExit("verification requires assertions; do not run with python -O")

    args = parse_args()
    assert args.max_count >= 1
    assert args.max_parameter >= 1
    assert args.max_m >= 2

    beta_checks = check_beta_formulas(args.max_parameter)
    shell_checks = check_shell_compensation(args.max_parameter)
    cone_checks, minimum_plus, minimum_minus = check_extreme_cone(args.max_count)
    tree_checks, minimum_kappa, minimum_eta = check_actual_trees(args.max_m)

    summary = {
        "status": "PASS",
        "scope": (
            "Finite exact regression checks for the symbolic proof in "
            "the manuscript; the finite ranges do not replace "
            "the unbounded beta sign argument."
        ),
        "beta_formula_checks": beta_checks,
        "numerator_regrouping_checks": beta_checks,
        "plus_shell_compensation_checks": shell_checks,
        "minus_shell_exceptional_multiplicity_checks": 5,
        "beta_parameter_max": args.max_parameter,
        "extreme_cone_multisets_checked": cone_checks,
        "extreme_type_count_max": args.max_count,
        "minimum_extreme_kappa_plus": fraction_text(minimum_plus),
        "minimum_extreme_kappa_minus": fraction_text(minimum_minus),
        "rooted_trees_checked": tree_checks,
        "rooted_tree_max_m": args.max_m,
        "minimum_nonleaf_kappa_endpoint": fraction_text(minimum_kappa),
        "minimum_nonleaf_eta_endpoint": fraction_text(minimum_eta),
    }
    rendered = json.dumps(summary, indent=2, sort_keys=True)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
