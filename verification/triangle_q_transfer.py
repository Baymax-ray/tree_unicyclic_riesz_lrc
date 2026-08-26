#!/usr/bin/env python3
"""Construct the sound exact-slack lower bound for triangle atoms.

For a selected mask I, the exact one-coordinate identity gives

    U_I >= Q_I := S + sum_{i in I} D_i - (sum_{i in I} a_i + |I|) A.

This module constructs the cleared integer polynomial for Q_I.  It deliberately uses
the exact slack S, not an affine cycle-edge lower bound.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import combinations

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
from triangle_master import minus_derivative
from verify_triangle_small_atoms import normalized_quantities
from verify_triangle_boundary import (
    multi_add,
    multi_multiply,
    multi_scale,
    psi,
    weak_compositions,
)


def psi_poly(left, middle, right):
    u0, u1, u2 = left
    v0, v1, v2 = middle
    w0, w1, w2 = right
    result = multi_scale(multi_multiply(multi_multiply(u0, v0), w0), Fraction(3, 4))
    for term in (
        multi_multiply(multi_multiply(u0, v2), w2),
        multi_multiply(multi_multiply(v0, u2), w2),
        multi_multiply(multi_multiply(w0, u2), v2),
    ):
        result = multi_add(result, term, Fraction(3, 4))
    for term in (
        multi_multiply(multi_multiply(u1, v1), w2),
        multi_multiply(multi_multiply(u1, w1), v2),
        multi_multiply(multi_multiply(v1, w1), u2),
    ):
        result = multi_add(result, term, Fraction(-1))
    return result


def exact_q_polynomial(mask):
    data = [local_data(index) for index in range(3)]
    states = [item[0] for item in data]
    plus_derivatives = [item[1] for item in data]
    minus_derivatives = [minus_derivative(state) for state in states]
    area = phi_poly(*states)
    radial = constant(4 - sum(mask))
    for index in range(3):
        radial = add_many(
            radial,
            multi_scale(VARIABLES[index], 2 - mask[index]),
            VARIABLES[index + 3],
        )
    result = multi_multiply(radial, area)
    result = multi_add(result, psi_poly(*states), Fraction(-1))
    for index in range(3):
        others = [states[other] for other in range(3) if other != index]
        result = multi_add(
            result,
            phi_poly(plus_derivatives[index], *others),
            Fraction(-1),
        )
        if mask[index]:
            result = multi_add(
                result,
                phi_poly(minus_derivatives[index], *others),
            )
    assert all(value.denominator == 1 for value in result.values())
    return result


def normalized_minus_derivative(minus, plus, index):
    from verify_triangle_small_atoms import normalized_state
    from verify_triangle_boundary import phi

    states = [normalized_state(minus[i], plus[i]) for i in range(3)]
    _, mean, second = states[index]
    vector = (Fraction(0), 1 - mean, -2 + 4 * mean - 2 * second)
    others = [states[i] for i in range(3) if i != index]
    return phi(vector, *others)


def exact_q(minus, plus, mask):
    area, slack = normalized_quantities(minus, plus)
    return (
        slack
        + sum(
            normalized_minus_derivative(minus, plus, index)
            for index in range(3)
            if mask[index]
        )
        - (sum(minus[index] for index in range(3) if mask[index]) + sum(mask))
        * area
    )


def denominator(minus, plus):
    value = 1
    for index in range(3):
        nu = minus[index] + plus[index] + 2
        value *= nu * (nu + 1)
    return value


def scan(mask_size):
    mask = tuple(index < mask_size for index in range(3))
    polynomial = exact_q_polynomial(mask)
    rows = []
    for base in weak_compositions(9, 3):
        replacements = tuple(
            add_many(VARIABLES[index], constant(base[index]))
            for index in range(3)
        ) + tuple(
            add_many(VARIABLES[index + 3], constant(mask[index]))
            for index in range(3)
        )
        chart = substitute6(polynomial, replacements)
        coefficients = to_newton(chart)
        negatives = [(key, value) for key, value in coefficients.items() if value < 0]
        origin = tuple(base) + tuple(int(bit) for bit in mask)
        assert evaluate(polynomial, origin) == denominator(base, origin[3:]) * exact_q(
            base, origin[3:], mask
        )
        rows.append(
            {
                "base_minus": base,
                "terms": len(coefficients),
                "negative_count": len(negatives),
                "minimum": str(min(coefficients.values())),
                "negative_samples": [
                    {"exponent": exponent, "coefficient": str(value)}
                    for exponent, value in negatives[:8]
                ],
            }
        )
    return {
        "mask": "".join("1" if bit else "0" for bit in mask),
        "charts": len(rows),
        "direct_newton_charts": sum(not row["negative_count"] for row in rows),
        "failed_charts": sum(bool(row["negative_count"]) for row in rows),
        "failures": [row for row in rows if row["negative_count"]][:12],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mask-size", type=int, choices=(1, 2, 3))
    args = parser.parse_args()
    sizes = (args.mask_size,) if args.mask_size else (1, 2, 3)
    print(json.dumps([scan(size) for size in sizes], indent=2))


if __name__ == "__main__":
    main()
