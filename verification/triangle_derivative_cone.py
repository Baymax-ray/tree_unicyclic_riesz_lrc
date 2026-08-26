#!/usr/bin/env python3
"""Exact local derivative-cone certificates for the triangle proof.

Only the positive-plus local cone exported by this module is used in the
all-size closure.  The remaining exact routines record the nearby residual
identities and make the scope of that local certificate explicit.
"""

from __future__ import annotations

import json
from fractions import Fraction
from itertools import product

from triangle_symbolic import evaluate
from triangle_master import (
    exact_master,
    master_polynomial,
)
from verify_triangle_small_atoms import (
    normalized_atom,
    normalized_quantities,
)
from triangle_conditional import (
    direct_charge,
    local_moments,
)
from verify_triangle_boundary import weak_compositions


def newton_coefficients(values):
    coefficients = []
    sequence = list(values)
    while sequence:
        coefficients.append(sequence[0])
        sequence = [
            sequence[index + 1] - sequence[index]
            for index in range(len(sequence) - 1)
        ]
    return coefficients


def polynomial_degree(polynomial, index):
    return max(exponent[index] for exponent in polynomial)


def univariate_certificate(polynomial, variable, base, fixed):
    degree = polynomial_degree(polynomial, variable)
    values = []
    for offset in range(degree + 1):
        point = list(fixed)
        point[variable] = base + offset
        values.append(evaluate(polynomial, tuple(point)))
    coefficients = newton_coefficients(values)
    assert all(value >= 0 for value in coefficients)
    return coefficients


def product_newton(function, degrees):
    values = {}
    for point in product(
        *(range(degree + 1) for degree in degrees)
    ):
        values[point] = Fraction(function(*point))
    transformed = dict(values)
    for axis, degree in enumerate(degrees):
        other_axes = [index for index in range(len(degrees)) if index != axis]
        for other in product(
            *(range(degrees[index] + 1) for index in other_axes)
        ):
            point = [0] * len(degrees)
            for index, coordinate in zip(other_axes, other):
                point[index] = coordinate
            sequence = []
            for coordinate in range(degree + 1):
                point[axis] = coordinate
                sequence.append(transformed[tuple(point)])
            differences = newton_coefficients(sequence)
            for coordinate, difference in enumerate(differences):
                point[axis] = coordinate
                transformed[tuple(point)] = difference
    return transformed


def verify_local_derivative_cone():
    # Put k=1+t.  The same determinant margin proves both
    # D <= (a+5/4)A and D >= -(a+13/4)A for every square generator.
    determinant = product_newton(
        lambda a, t: (
            (Fraction(a) + Fraction(5, 4))
            * (Fraction(a) + Fraction(13, 4))
            * (2 * (t + 1) + 1)
            - (a + (t + 1) + 3) * (2 * a + 3)
        ),
        (2, 1),
    )
    assert all(value >= 0 for value in determinant.values())
    assert determinant[(0, 0)] == Fraction(3, 16)

    edge_upper = product_newton(
        lambda a, t: (
            (Fraction(a) + Fraction(5, 4)) * (2 * (t + 1) + 1)
            - 2 * (a - (t + 1) + 2)
        ),
        (1, 1),
    )
    edge_lower = product_newton(
        lambda a, t: (
            (Fraction(a) + Fraction(13, 4)) * (2 * (t + 1) + 1)
            + 2 * (a - (t + 1) + 2)
        ),
        (1, 1),
    )
    assert all(value >= 0 for value in edge_upper.values())
    assert all(value >= 0 for value in edge_lower.values())

    # At k=0, the upper constant 2a+4 covers both square generators;
    # the edge generator is an equality.
    zero_plus_square = product_newton(
        lambda a: (
            (2 * a + 4) * (2 * a + 6)
            - (a + 3) * (2 * a + 3)
        ),
        (2,),
    )
    assert all(value >= 0 for value in zero_plus_square.values())
    assert all(
        (2 * a + 4) - 2 * (a + 2) == 0
        for a in range(12)
    )

    return {
        "positive_plus_square_determinant": [
            str(determinant[key]) for key in sorted(determinant)
        ],
        "positive_plus_edge_upper": [
            str(edge_upper[key]) for key in sorted(edge_upper)
        ],
        "positive_plus_edge_lower": [
            str(edge_lower[key]) for key in sorted(edge_lower)
        ],
        "zero_plus_square_determinant": [
            str(zero_plus_square[key]) for key in sorted(zero_plus_square)
        ],
        "conclusion": (
            "For k>=1, -(a+13/4)A <= D <= (a+5/4)A; "
            "for k=0, D <= (2a+4)A, on the full conditional W cone."
        ),
    }


def verify_one_selected_residue():
    # Selected vertex 0; unselected complement J={1,2}.
    polynomial = master_polynomial((1, 2))
    rows = 0
    coefficient_count = 0
    zero_coefficients = 0
    minimum_positive = None
    for other_minus in range(4):
        if other_minus * 6 + 1 > 18:
            continue
        base = 9 - other_minus
        for minus_pair in weak_compositions(other_minus, 2):
            plus_limit = 18 - 6 * other_minus
            for plus_total in range(1, plus_limit + 1):
                for plus in weak_compositions(plus_total, 3):
                    if not plus[0]:
                        continue
                    fixed = (0, minus_pair[0], minus_pair[1], *plus)
                    coefficients = univariate_certificate(
                        polynomial, 0, base, fixed
                    )
                    rows += 1
                    coefficient_count += len(coefficients)
                    zero_coefficients += sum(value == 0 for value in coefficients)
                    positives = [value for value in coefficients if value > 0]
                    if positives:
                        candidate = min(positives)
                        if minimum_positive is None or candidate < minimum_positive:
                            minimum_positive = candidate
    assert rows > 0 and minimum_positive is not None
    return {
        "residual_parameter_rows": rows,
        "newton_coefficients": coefficient_count,
        "zero_coefficients": zero_coefficients,
        "minimum_positive": str(minimum_positive),
        "residual_condition": "6*M_complement+K<=18",
    }


def verify_two_selected_residue():
    # Selected vertices 0,1; unselected J={2} has k_2=0.
    polynomial = master_polynomial((2,))
    rows = 0
    coefficient_count = 0
    zero_coefficients = 0
    minimum_positive = None
    for selected_minus in range(9):
        plus_limit = 26 - 3 * selected_minus
        if plus_limit < 2:
            continue
        base = 9 - selected_minus
        for minus_pair in weak_compositions(selected_minus, 2):
            for plus_total in range(2, plus_limit + 1):
                for shifted in weak_compositions(plus_total - 2, 2):
                    plus = (shifted[0] + 1, shifted[1] + 1, 0)
                    fixed = (*minus_pair, 0, *plus)
                    coefficients = univariate_certificate(
                        polynomial, 2, base, fixed
                    )
                    rows += 1
                    coefficient_count += len(coefficients)
                    zero_coefficients += sum(value == 0 for value in coefficients)
                    positives = [value for value in coefficients if value > 0]
                    if positives:
                        candidate = min(positives)
                        if minimum_positive is None or candidate < minimum_positive:
                            minimum_positive = candidate
    assert rows > 0 and minimum_positive is not None
    return {
        "residual_parameter_rows": rows,
        "newton_coefficients": coefficient_count,
        "zero_coefficients": zero_coefficients,
        "minimum_positive": str(minimum_positive),
        "residual_condition": "3*M_selected+K<=26 and k_unselected=0",
    }


def expected_gamma(minus, plus):
    moments = [local_moments(minus[index], plus[index]) for index in range(3)]
    return sum(
        (
            moments[index][1]
            + moments[(index + 1) % 3][1]
            - 2 * moments[index][0] * moments[(index + 1) % 3][0]
        )
        * (1 + moments[(index + 2) % 3][0])
        for index in range(3)
    )


def bounded_identity_audit(max_total=12):
    checked = 0
    minimum_atom = None
    minimum_edge = None
    minimum_master = None
    negative_master_count = 0
    first_negative_master = None
    for total in range(9, max_total + 1):
        for values in weak_compositions(total, 6):
            minus = values[::2]
            plus = values[1::2]
            if sum(minus) < 9:
                continue
            area, _ = normalized_quantities(minus, plus)
            edge_base = (
                Fraction(4 * sum(minus) + sum(plus), 3) - 3
            ) * area + expected_gamma(minus, plus)
            for mask in product((0, 1), repeat=3):
                if any(mask[index] and not plus[index] for index in range(3)):
                    continue
                edge = edge_base + sum(
                    direct_charge(minus, plus, index)
                    for index in range(3)
                    if mask[index]
                )
                atom = normalized_atom(minus, plus, mask)
                unselected = tuple(
                    index for index in range(3) if not mask[index]
                )
                master = exact_master(minus, plus, unselected)
                assert atom >= edge >= master, {
                    "minus": minus,
                    "plus": plus,
                    "mask": mask,
                    "atom": str(atom),
                    "edge": str(edge),
                    "master": str(master),
                }
                if master < 0:
                    negative_master_count += 1
                    if first_negative_master is None:
                        first_negative_master = {
                            "minus": minus,
                            "plus": plus,
                            "mask": mask,
                            "master": str(master),
                        }
                checked += 1
                minimum_atom = atom if minimum_atom is None else min(minimum_atom, atom)
                minimum_edge = edge if minimum_edge is None else min(minimum_edge, edge)
                minimum_master = (
                    master if minimum_master is None else min(minimum_master, master)
                )
    assert minimum_atom is not None
    return {
        "max_total": max_total,
        "states_checked": checked,
        "minimum_atom": str(minimum_atom),
        "minimum_edge_lower": str(minimum_edge),
        "minimum_master_lower": str(minimum_master),
        "negative_master_count": negative_master_count,
        "first_negative_master": first_negative_master,
        "checks": "actual atom >= edge lower >= corrected Stein master lower",
    }


def main():
    report = {
        "verifier": "triangle_derivative_cone.py",
        "arithmetic": "fractions.Fraction and exact product/univariate Newton coefficients",
        "local_derivative_cone": verify_local_derivative_cone(),
        "one_selected_residue": verify_one_selected_residue(),
        "two_selected_residue": verify_two_selected_residue(),
        "bounded_identity_audit": bounded_identity_audit(),
        "analytic_cases": "withdrawn: the earlier master normalization was incorrect",
        "theorem": "none; this script verifies reusable components only",
        "scope": (
            "The corrected master is allowed to be negative.  Use "
            "verify_triangle_mixed_closure.py for the sound closure."
        ),
        "status": "PASS_COMPONENTS_ONLY_CLOSURE_WITHDRAWN",
    }
    print(json.dumps(report, indent=2))
    print("PASS_COMPONENTS_ONLY_CLOSURE_WITHDRAWN")


if __name__ == "__main__":
    main()
