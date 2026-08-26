#!/usr/bin/env python3
"""Exact complement-derivative master for the triangle atom proof.

For J the unselected vertices and M=sum(a), define

    P_J = (M/3 + M_J + K/3 + |J| - 10) A
          + Gamma_+ + Gamma_- - sum_{j in J} D_j,

where D_j=E[(1-X_j) partial_j W].  Nonnegativity for M>=9 and
|J|<=2, with positive plus count on the complement of J, combines with the
selected-charge Stein comparison to prove the edge-amortized lower atom.

The exported formulas are used only as a lower comparison and as an
independent cross-check; the decisive finite sign check evaluates ``Q_I``.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import product

from triangle_symbolic import (
    VARIABLES,
    add_many,
    constant,
    evaluate,
    local_data,
    phi_poly,
    substitute6,
    to_newton,
)
from verify_triangle_small_atoms import normalized_quantities
from triangle_conditional import local_moments
from verify_triangle_boundary import (
    multi_add,
    multi_multiply,
    multi_scale,
    weak_compositions,
)


ZERO6 = (0,) * 6


def minus_derivative(state):
    denominator, first, second = state
    return (
        {},
        add_many(denominator, multi_scale(first, -1)),
        add_many(
            multi_scale(first, 4),
            multi_scale(second, -2),
            multi_scale(denominator, -2),
        ),
    )


def master_polynomial(unselected):
    data = [local_data(index) for index in range(3)]
    states = [item[0] for item in data]
    plus_derivatives = [item[1] for item in data]
    minus_derivatives = [minus_derivative(state) for state in states]
    area = phi_poly(states[0], states[1], states[2])
    plus_terms = []
    minus_terms = []
    for index in range(3):
        others = [states[other] for other in range(3) if other != index]
        plus_terms.append(phi_poly(plus_derivatives[index], *others))
        minus_terms.append(phi_poly(minus_derivatives[index], *others))

    gamma_sum = multi_scale(area, 8)
    for index in range(3):
        gamma_sum = multi_add(gamma_sum, minus_terms[index])
        gamma_sum = multi_add(gamma_sum, plus_terms[index], Fraction(-1))

    coefficient = constant(3 * (len(unselected) - 10))
    for index in range(3):
        weight = 4 if index in unselected else 1
        coefficient = add_many(
            coefficient,
            multi_scale(VARIABLES[index], weight),
            VARIABLES[index + 3],
        )
    result = multi_add(
        # Three times P_J clears the K/3 coefficient.
        multi_multiply(coefficient, area),
        multi_scale(gamma_sum, 3),
    )
    for index in unselected:
        result = multi_add(result, minus_terms[index], Fraction(-3))
    assert all(value.denominator == 1 for value in result.values())
    return result


def exact_master(minus, plus, unselected):
    moments = [local_moments(minus[i], plus[i]) for i in range(3)]
    area, _ = normalized_quantities(minus, plus)
    pair = []
    for index in range(3):
        nxt = (index + 1) % 3
        pair.append(
            moments[index][1]
            + moments[nxt][1]
            - 2 * moments[index][0] * moments[nxt][0]
        )
    gamma_sum = 2 * sum(pair)
    derivatives = []
    for index in range(3):
        left = (index + 1) % 3
        right = (index + 2) % 3
        mean, second, _ = moments[index]
        left_mean, left_second, _ = moments[left]
        right_mean, right_second, _ = moments[right]
        other_pair = left_second + right_second - 2 * left_mean * right_mean
        derivatives.append(
            (1 - right_second)
            * (mean - second - left_mean + mean * left_mean)
            + (1 - left_second)
            * (mean - second - right_mean + mean * right_mean)
            - (mean - second) * other_pair
        )
    coefficient = (
        Fraction(sum(minus), 3)
        + sum(minus[index] for index in unselected)
        + Fraction(sum(plus), 3)
        + len(unselected)
        - 10
    )
    return coefficient * area + gamma_sum - sum(
        derivatives[index] for index in unselected
    )


def denominator(minus, plus):
    value = 1
    for index in range(3):
        nu = minus[index] + plus[index] + 2
        value *= nu * (nu + 1)
    return value


def scan(size):
    assert size in (1, 2)
    unselected = tuple(range(3 - size, 3))
    polynomial = master_polynomial(unselected)
    rows = []
    crosschecks = 0
    for base in weak_compositions(9, 3):
        replacements = tuple(
            add_many(VARIABLES[index], constant(base[index]))
            for index in range(3)
        ) + tuple(
            add_many(
                VARIABLES[index + 3],
                constant(0 if index in unselected else 1),
            )
            for index in range(3)
        )
        chart = substitute6(polynomial, replacements)
        coefficients = to_newton(chart)
        negatives = [
            (exponent, value)
            for exponent, value in coefficients.items()
            if value < 0
        ]
        origin = tuple(base) + tuple(
            0 if index in unselected else 1 for index in range(3)
        )
        assert evaluate(polynomial, origin) == (
            3 * denominator(origin[:3], origin[3:])
            * exact_master(origin[:3], origin[3:], unselected)
        )
        crosschecks += 1
        rows.append({
            "base_minus": base,
            "terms": len(coefficients),
            "negative_count": len(negatives),
            "minimum": str(min(coefficients.values())),
            "negative_samples": [
                {"exponent": exponent, "coefficient": str(value)}
                for exponent, value in negatives[:8]
            ],
        })
    return {
        "selected_vertices": size,
        "unselected": unselected,
        "charts": len(rows),
        "crosschecks": crosschecks,
        "direct_newton_charts": sum(not row["negative_count"] for row in rows),
        "failed_charts": sum(bool(row["negative_count"]) for row in rows),
        "failures": [row for row in rows if row["negative_count"]][:20],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selected", type=int, choices=(1, 2))
    args = parser.parse_args()
    sizes = (args.selected,) if args.selected else (1, 2)
    print(json.dumps([scan(size) for size in sizes], indent=2))


if __name__ == "__main__":
    main()
