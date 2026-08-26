#!/usr/bin/env python3
"""Exact cleared edge-atom polynomial used for symbolic cross-checks."""

from __future__ import annotations

import json
from fractions import Fraction
from itertools import combinations, permutations, product

from verify_triangle_small_atoms import (
    canonical_minus_patterns,
    coefficient_fingerprint,
    forward_difference_coefficients,
    normalized_quantities,
)
from triangle_conditional import (
    direct_charge,
    local_moments,
)


Triple = tuple[int, int, int]


def expected_gamma(minus: Triple, plus: Triple) -> Fraction:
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


def cleared_edge_atom(minus: Triple, plus: Triple, mask: Triple) -> Fraction:
    """Three times D_I times the edge-charge lower bound for U_I."""

    area, _ = normalized_quantities(minus, plus)
    value = (
        Fraction(4 * sum(minus) + sum(plus), 3) - 3
    ) * area + expected_gamma(minus, plus)
    value += sum(
        direct_charge(minus, plus, index)
        for index in range(3)
        if mask[index]
    )
    denominator = 1
    for index in range(3):
        nu = minus[index] + plus[index] + 2
        denominator *= nu * (nu + 1)
        if mask[index]:
            denominator *= 2 * plus[index] - 1
    return 3 * denominator * value


def shifted_four_chart(mask: Triple) -> dict[str, object]:
    degrees = (3, 3, 3) + tuple(4 if bit else 3 for bit in mask)

    def evaluator(point: tuple[int, ...]) -> Fraction:
        minus = (point[0], point[1], point[2] + 4)
        plus = tuple(point[3 + index] + mask[index] for index in range(3))
        return cleared_edge_atom(minus, plus, mask)

    values = {
        point: evaluator(point)
        for point in product(*(range(degree + 1) for degree in degrees))
    }
    coefficients = forward_difference_coefficients(values, degrees)
    return {
        "mask": "".join(map(str, mask)),
        "degree_bounds": degrees,
        **coefficient_fingerprint(coefficients),
        "negative_samples": [
            {"exponent": exponent, "coefficient": str(value)}
            for exponent, value in coefficients.items()
            if value < 0
        ][:12],
    }


def fixed_minus_cell(
    minus: Triple,
    mask: Triple,
    zero: frozenset[int],
    order: tuple[int, ...],
) -> dict[str, object]:
    original_degrees = tuple(4 if mask[index] else 3 for index in range(3))
    degrees = tuple(
        sum(original_degrees[index] for index in order[position:])
        for position in range(len(order))
    )

    def evaluator(point: tuple[int, ...]) -> Fraction:
        plus = [0, 0, 0]
        running = 1
        for position, index in enumerate(order):
            running += point[position]
            plus[index] = running
        return cleared_edge_atom(minus, tuple(plus), mask)

    if degrees:
        values = {
            point: evaluator(point)
            for point in product(*(range(degree + 1) for degree in degrees))
        }
        coefficients = forward_difference_coefficients(values, degrees)
    else:
        coefficients = {(): evaluator(())}
    row = {
        "minus": minus,
        "mask": "".join(map(str, mask)),
        "zero": sorted(zero),
        "order": order,
        **coefficient_fingerprint(coefficients),
    }
    row["negative_samples"] = [
        {"exponent": exponent, "coefficient": str(value)}
        for exponent, value in coefficients.items()
        if value < 0
    ][:12]
    if row["negative_count"]:
        row["nonzero_coefficients"] = [
            {"exponent": exponent, "coefficient": str(value)}
            for exponent, value in coefficients.items()
            if value
        ]
    return row


def fixed_minus_layer(total: int) -> dict[str, object]:
    rows = []
    for minus in canonical_minus_patterns(total):
        for mask in product((0, 1), repeat=3):
            unselected = [index for index in range(3) if not mask[index]]
            for zero_size in range(len(unselected) + 1):
                for zero_tuple in combinations(unselected, zero_size):
                    zero = frozenset(zero_tuple)
                    positive = tuple(index for index in range(3) if index not in zero)
                    for order in permutations(positive):
                        rows.append(fixed_minus_cell(minus, mask, zero, order))
    return {
        "total": total,
        "cells": len(rows),
        "negative_cells": sum(row["negative_count"] > 0 for row in rows),
        "minimum_constant": min(
            row["minimum_positive"] for row in rows
            if row["minimum_positive"] is not None
        ),
        "negative_samples": [row for row in rows if row["negative_count"] > 0][:12],
    }
def main() -> None:
    rows = [shifted_four_chart(mask) for mask in product((0, 1), repeat=3)]
    layers = [fixed_minus_layer(total) for total in range(1, 13)]
    print(json.dumps({"shifted_four": rows, "fixed_layers": layers}, indent=2))


if __name__ == "__main__":
    main()
