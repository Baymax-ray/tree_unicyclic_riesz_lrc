#!/usr/bin/env python3
"""Exact small-minus certificates for the generalized mixed triangle atom.

This module proves the all-size effective-plus cones for genuine-minus
totals 1 through 8 and the k=(1,1,1) full-mask family. The conditional tails
and finite residual in verify_triangle_mixed_closure.py complete the general
multi-minus theorem; bounded scans here are regression checks only.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path

from verify_triangle_boundary import (
    bag_state,
    boundary_slack,
    fraction_text,
    phi,
    psi,
    weak_compositions,
)


Triple = tuple[int, int, int]


def normalized_state(minus: int, plus: int) -> tuple[Fraction, ...]:
    nu = minus + plus + 2
    delta = plus - minus - 1
    return (
        Fraction(1),
        Fraction(delta, nu),
        Fraction(2 * delta * delta - nu * (nu - 1), nu * (nu + 1)),
    )


def derivative_vector(state: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    _, first, second = state
    return (Fraction(0), 1 + first, 2 + 4 * first + 2 * second)


@cache
def normalized_quantities(minus: Triple, plus: Triple) -> tuple[Fraction, Fraction]:
    states = tuple(normalized_state(minus[i], plus[i]) for i in range(3))
    area = phi(states[0], states[1], states[2])
    radial_count = sum(2 * minus[i] + plus[i] for i in range(3))
    slack = (4 + radial_count) * area - psi(states[0], states[1], states[2])
    for index in range(3):
        others = [states[i] for i in range(3) if i != index]
        slack -= phi(derivative_vector(states[index]), others[0], others[1])
    return area, slack


def normalized_atom(minus: Triple, plus: Triple, mask: Triple) -> Fraction:
    area, slack = normalized_quantities(minus, plus)
    value = slack
    for index in range(3):
        if not mask[index]:
            continue
        assert plus[index] >= 1
        previous = list(plus)
        previous[index] -= 1
        previous_area, _ = normalized_quantities(minus, tuple(previous))
        ratio = Fraction(minus[index] + plus[index] + 1, 2 * plus[index] - 1)
        value += plus[index] * (area - ratio * previous_area)
    return value


def cleared_atom(minus: Triple, plus: Triple, mask: Triple) -> Fraction:
    denominator = 1
    for index in range(3):
        nu = minus[index] + plus[index] + 2
        denominator *= nu * (nu + 1)
        if mask[index]:
            denominator *= 2 * plus[index] - 1
    return normalized_atom(minus, plus, mask) * denominator


def forward_difference_coefficients(
    values: dict[tuple[int, ...], Fraction], degrees: tuple[int, ...]
) -> dict[tuple[int, ...], Fraction]:
    """Coefficients in the product basis prod binom(x_i,e_i)."""

    transformed = dict(values)
    dimensions = len(degrees)
    for axis, degree in enumerate(degrees):
        other_axes = [index for index in range(dimensions) if index != axis]
        for other in product(*(range(degrees[index] + 1) for index in other_axes)):
            point = [0] * dimensions
            for index, coordinate in zip(other_axes, other):
                point[index] = coordinate
            sequence = []
            for coordinate in range(degree + 1):
                point[axis] = coordinate
                sequence.append(transformed[tuple(point)])
            differences = []
            while sequence:
                differences.append(sequence[0])
                sequence = [
                    sequence[index + 1] - sequence[index]
                    for index in range(len(sequence) - 1)
                ]
            for coordinate, difference in enumerate(differences):
                point[axis] = coordinate
                transformed[tuple(point)] = difference
    return transformed


def verify_degree_bound(evaluator, degrees: tuple[int, ...]) -> None:
    """Regression check, not the source of the a priori degree bound.

    Clearing prod_i nu_i(nu_i+1) and each selected (2k_i-1) gives degree
    at most 3 in an unselected k_i and 4 in a selected k_i. These bounds
    follow directly from the quadratic moment numerators and affine
    charges. Ordered-chamber substitution adds the affected degrees.
    The complete grid with those proven bounds determines the polynomial;
    the additional zero differences merely audit its implementation.
    """

    dimensions = len(degrees)
    for axis, degree in enumerate(degrees):
        other_axes = [index for index in range(dimensions) if index != axis]
        for other in product(*(range(degrees[index] + 1) for index in other_axes)):
            point = [0] * dimensions
            for index, coordinate in zip(other_axes, other):
                point[index] = coordinate
            sequence = []
            for coordinate in range(degree + 2):
                point[axis] = coordinate
                sequence.append(evaluator(tuple(point)))
            for _ in range(degree + 1):
                sequence = [
                    sequence[index + 1] - sequence[index]
                    for index in range(len(sequence) - 1)
                ]
            assert sequence == [0]


def coefficient_fingerprint(coefficients: dict[tuple[int, ...], Fraction]):
    nonzero = [value for value in coefficients.values() if value]
    positives = [value for value in nonzero if value > 0]
    negatives = [value for value in nonzero if value < 0]
    return {
        "coefficient_count": len(coefficients),
        "nonzero_count": len(nonzero),
        "negative_count": len(negatives),
        "zero_count": len(coefficients) - len(nonzero),
        "minimum_positive": None if not positives else fraction_text(min(positives)),
        "maximum": None if not nonzero else fraction_text(max(nonzero)),
        "sum": fraction_text(sum(coefficients.values(), Fraction(0))),
    }


def one_minus_cell(mask: Triple, zero: frozenset[int], order: tuple[int, ...]):
    minus = (0, 0, 1)
    original_degrees = tuple(4 if mask[index] else 3 for index in range(3))
    degrees = tuple(sum(original_degrees[index] for index in order[position:])
                    for position in range(len(order)))

    def plus_at(point: tuple[int, ...]) -> Triple:
        plus = [0, 0, 0]
        running = 1
        for position, index in enumerate(order):
            running += point[position]
            plus[index] = running
        return tuple(plus)

    def evaluator(point: tuple[int, ...]) -> Fraction:
        return cleared_atom(minus, plus_at(point), mask)

    if degrees:
        values = {
            point: evaluator(point)
            for point in product(*(range(degree + 1) for degree in degrees))
        }
        coefficients = forward_difference_coefficients(values, degrees)
        verify_degree_bound(evaluator, degrees)
    else:
        coefficients = {(): evaluator(())}
    assert all(value >= 0 for value in coefficients.values())
    unit_axis_coefficients = []
    for axis in range(len(degrees)):
        exponent = [0] * len(degrees)
        exponent[axis] = 1
        unit_axis_coefficients.append(coefficients[tuple(exponent)])
    return {
        "mask": "".join(map(str, mask)),
        "zero_coordinates": sorted(zero),
        "positive_coordinate_order": order,
        "degree_bounds": degrees,
        **coefficient_fingerprint(coefficients),
        "constant": fraction_text(coefficients[(0,) * len(degrees)]),
        "unit_axis_coefficients": [
            fraction_text(value) for value in unit_axis_coefficients
        ],
    }


def verify_one_minus_atom_theorem():
    rows = []
    zero_cells = []
    for mask in product((0, 1), repeat=3):
        unselected = [index for index in range(3) if not mask[index]]
        for zero_size in range(len(unselected) + 1):
            for zero_tuple in combinations(unselected, zero_size):
                zero = frozenset(zero_tuple)
                positive = tuple(index for index in range(3) if index not in zero)
                for order in permutations(positive):
                    row = one_minus_cell(mask, zero, order)
                    rows.append(row)
                    if row["constant"] == "0":
                        zero_cells.append(row)
    assert zero_cells
    assert all(row["mask"] == "111" for row in zero_cells)
    assert all(row["zero_coordinates"] == [] for row in zero_cells)
    # Every zero cell has k=(1,1,1) at its origin.  All nonconstant Newton
    # coefficients are strictly positive, so this is the only zero state.
    assert all(
        all(Fraction(value) > 0 for value in row["unit_axis_coefficients"])
        for row in zero_cells
    )
    assert normalized_atom((0, 0, 1), (1, 1, 1), (1, 1, 1)) == 0
    return {
        "status": "PASS",
        "statement": (
            "T_a(k,j)>=0 for sum(a)=1 and every extreme Boolean mask; "
            "equality only at a permutation of a=(0,0,1), k=j=(1,1,1)"
        ),
        "ordered_cells_checked": len(rows),
        "zero_cell_count_due_to_overlapping_order_chambers": len(zero_cells),
        "cells": rows,
    }


def canonical_minus_patterns(total: int) -> list[Triple]:
    """Sorted representatives of the permutation orbits with fixed sum."""

    return [
        values
        for values in weak_compositions(total, 3)
        if tuple(sorted(values)) == values
    ]


def fixed_minus_coefficients(
    minus: Triple,
    mask: Triple,
    zero: frozenset[int],
    order: tuple[int, ...],
):
    """Reconstruct one ordered effective-plus chamber at fixed minus data."""

    original_degrees = tuple(4 if mask[index] else 3 for index in range(3))
    degrees = tuple(
        sum(original_degrees[index] for index in order[position:])
        for position in range(len(order))
    )

    def plus_at(point: tuple[int, ...]) -> Triple:
        plus = [0, 0, 0]
        running = 1
        for position, index in enumerate(order):
            running += point[position]
            plus[index] = running
        return tuple(plus)

    def evaluator(point: tuple[int, ...]) -> Fraction:
        return cleared_atom(minus, plus_at(point), mask)

    if degrees:
        values = {
            point: evaluator(point)
            for point in product(*(range(degree + 1) for degree in degrees))
        }
        coefficients = forward_difference_coefficients(values, degrees)
        verify_degree_bound(evaluator, degrees)
    else:
        coefficients = {(): evaluator(())}
    return coefficients, degrees


def fixed_minus_cell(
    minus: Triple,
    mask: Triple,
    zero: frozenset[int],
    order: tuple[int, ...],
):
    """One coefficientwise-positive fixed-minus chamber."""

    coefficients, degrees = fixed_minus_coefficients(minus, mask, zero, order)
    assert all(value >= 0 for value in coefficients.values())
    constant = coefficients[(0,) * len(degrees)]
    assert constant > 0
    return {
        "minus": minus,
        "mask": "".join(map(str, mask)),
        "zero_coordinates": sorted(zero),
        "positive_coordinate_order": order,
        "degree_bounds": degrees,
        **coefficient_fingerprint(coefficients),
        "constant": fraction_text(constant),
    }


def verify_two_and_three_minus_atom_theorem():
    """All-size certificates for the next two fixed-minus layers."""

    layers = []
    for total in (2, 3):
        rows = []
        for minus in canonical_minus_patterns(total):
            for mask in product((0, 1), repeat=3):
                unselected = [index for index in range(3) if not mask[index]]
                for zero_size in range(len(unselected) + 1):
                    for zero_tuple in combinations(unselected, zero_size):
                        zero = frozenset(zero_tuple)
                        positive = tuple(
                            index for index in range(3) if index not in zero
                        )
                        for order in permutations(positive):
                            rows.append(
                                fixed_minus_cell(minus, mask, zero, order)
                            )
        layers.append({
            "total_minus": total,
            "minus_orbit_representatives": canonical_minus_patterns(total),
            "ordered_cells_checked": len(rows),
            "minimum_constant": fraction_text(
                min(Fraction(row["constant"]) for row in rows)
            ),
            "cells": rows,
        })
    assert [layer["ordered_cells_checked"] for layer in layers] == [158, 237]
    return {
        "status": "PASS",
        "statement": (
            "T_a(k,j)>0 for sum(a) in {2,3}, every effective count k, "
            "and every admissible j"
        ),
        "layers": layers,
    }


def evaluate_newton(coefficients, point: tuple[int, ...]) -> Fraction:
    answer = Fraction(0)
    for exponent, coefficient in coefficients.items():
        term = coefficient
        for coordinate, degree in zip(point, exponent):
            term *= comb(coordinate, degree)
        answer += term
    return answer


def shell(coefficients, axis: int, level: int):
    answer = {}
    for exponent, coefficient in coefficients.items():
        if exponent[axis] != level:
            continue
        reduced = exponent[:axis] + exponent[axis + 1:]
        answer[reduced] = coefficient
    return answer


def discriminant_certificate(coefficients, axis: int):
    """Prove a cubic Newton polynomial positive via its quadratic truncation."""

    highest = max(exponent[axis] for exponent in coefficients)
    if highest < 2:
        return None
    shells = [shell(coefficients, axis, level) for level in range(highest + 1)]
    if not all(value >= 0 for value in shells[0].values()):
        return None
    if not all(
        value >= 0
        for current in shells[2:]
        for value in current.values()
    ):
        return None
    dimensions = len(next(iter(coefficients))) - 1
    zero_point = (0,) * dimensions
    if shells[0].get(zero_point, Fraction(0)) <= 0:
        return None
    if shells[2].get(zero_point, Fraction(0)) <= 0:
        return None

    shell_degrees = [
        tuple(
            max((exponent[index] for exponent in current), default=0)
            for index in range(dimensions)
        )
        for current in shells
    ]
    gap_degrees = tuple(
        max(
            shell_degrees[0][index] + shell_degrees[2][index],
            2 * max(shell_degrees[1][index], shell_degrees[2][index]),
        )
        for index in range(dimensions)
    )

    def gap(point: tuple[int, ...]) -> Fraction:
        p0 = evaluate_newton(shells[0], point)
        q1 = evaluate_newton(shells[1], point)
        q2 = evaluate_newton(shells[2], point)
        return 8 * p0 * q2 - (2 * q1 - q2) ** 2

    values = {
        point: gap(point)
        for point in product(*(range(degree + 1) for degree in gap_degrees))
    }
    gap_coefficients = forward_difference_coefficients(values, gap_degrees)
    verify_degree_bound(gap, gap_degrees)
    if not all(value >= 0 for value in gap_coefficients.values()):
        return None
    gap_constant = gap_coefficients[zero_point]
    if gap_constant <= 0:
        return None
    return {
        "gap_degree_bounds": gap_degrees,
        "gap_constant": fraction_text(gap_constant),
        "shell_constants": [
            fraction_text(current.get(zero_point, Fraction(0)))
            for current in shells
        ],
        "gap_fingerprint": coefficient_fingerprint(gap_coefficients),
    }


GAP7_DATA = {
    (0, 0, 1): {
        "group": {
            (2, 0, 2): 126420,
            (2, 2, 1): 43500,
            (2, 0, 3): 14040,
            (2, 1, 2): -180,
        },
        "scale": 60,
        "g_coefficients": (2107, 725, 234, 3),
        "discriminant_data": (3, 722, 2900, 78, 1951),
        "shifted_gap": (5580316, 6332132, 226191),
        "strict_lower_bound": 105750,
    },
    (1, 0, 1): {
        "group": {
            (3, 0, 2): 973800,
            (3, 2, 1): 270720,
            (3, 0, 3): 97200,
            (3, 1, 2): -4320,
        },
        "scale": 360,
        "g_coefficients": (2705, 752, 270, 12),
        "discriminant_data": (6, 370, 752, 90, 2525),
        "shifted_gap": (1888236, 2097256, 67644),
        "strict_lower_bound": 102600,
    },
}


GAP8_DATA = {
    ((0, 1, 7), (0, 0, 1)): {
        "x_order": 2,
        "quartet": (135092, 57572, 11160, 2196),
        "shifted_gap": (27537852672, 31704236800, 851848944),
        "strict_lower_bound": 148020,
    },
    ((0, 1, 7), (1, 0, 1)): {
        "x_order": 3,
        "quartet": (1044744, 355728, 79920, 19296),
        "shifted_gap": (1345935773952, 1510012224000, 37534040064),
        "strict_lower_bound": 144645,
    },
    ((0, 2, 6), (0, 0, 1)): {
        "x_order": 2,
        "quartet": (285360, 19692, 32616, 876),
        "shifted_gap": (22054193856, 23297567040, 855598320),
        "strict_lower_bound": 172260,
    },
    ((0, 2, 6), (1, 0, 1)): {
        "x_order": 3,
        "quartet": (2266920, 114480, 216864, 11088),
        "shifted_gap": (1022300683776, 1068385531392, 32979177216),
        "strict_lower_bound": 170100,
    },
}


def multiply_univariate(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for first, left_value in enumerate(left):
        for second, right_value in enumerate(right):
            result[first + second] += left_value * right_value
    return tuple(result)


def translate_univariate(polynomial, shift: int):
    return tuple(
        sum(
            polynomial[degree]
            * comb(degree, power)
            * shift ** (degree - power)
            for degree in range(power, len(polynomial))
        )
        for power in range(len(polynomial))
    )


def gap7_discrete_absorption_certificate(coefficients, mask: Triple):
    """Four-term quadratic absorption for the two layer-seven residuals."""

    if mask not in GAP7_DATA:
        return None
    data = GAP7_DATA[mask]
    negative = {
        exponent: value for exponent, value in coefficients.items() if value < 0
    }
    expected_negative = {
        exponent: Fraction(value)
        for exponent, value in data["group"].items()
        if value < 0
    }
    if negative != expected_negative:
        return None
    if any(coefficients[exponent] != value for exponent, value in data["group"].items()):
        return None
    remainder = dict(coefficients)
    for exponent in data["group"]:
        del remainder[exponent]
    if not all(value >= 0 for value in remainder.values()):
        return None
    if remainder[(0, 0, 0)] != data["strict_lower_bound"]:
        return None

    scale = data["scale"]
    first, second, third, fourth = data["g_coefficients"]
    x_order = next(iter(data["group"]))[0]
    assert data["group"] == {
        (x_order, 0, 2): scale * first,
        (x_order, 2, 1): scale * second,
        (x_order, 0, 3): scale * third,
        (x_order, 1, 2): -scale * fourth,
    }
    slope, constant, multiplier, z_slope, z_constant = data["discriminant_data"]
    positive_product = tuple(
        multiplier * value
        for value in multiply_univariate((-1, 1), (z_constant, z_slope))
    )
    square = multiply_univariate((constant, slope), (constant, slope))
    gap = tuple(positive_product[index] - square[index] for index in range(3))
    shifted = translate_univariate(gap, 2)
    assert shifted == data["shifted_gap"]
    assert all(value > 0 for value in shifted)
    return {
        "group": {str(exponent): value for exponent, value in data["group"].items()},
        "shifted_discriminant_gap": shifted,
        "strict_lower_bound": data["strict_lower_bound"],
    }


def gap8_discrete_absorption_certificate(
    coefficients, minus: Triple, mask: Triple
):
    """Four-term quadratic absorption for the four layer-eight residuals."""

    data = GAP8_DATA.get((minus, mask))
    if data is None:
        return None
    x_order = data["x_order"]
    first, second, third, fourth = data["quartet"]
    group = {
        (x_order, 0, 2): Fraction(first),
        (x_order, 2, 1): Fraction(second),
        (x_order, 0, 3): Fraction(third),
        (x_order, 1, 2): Fraction(-fourth),
    }
    negative = {
        exponent: value for exponent, value in coefficients.items() if value < 0
    }
    if negative != {(x_order, 1, 2): Fraction(-fourth)}:
        return None
    if any(coefficients[exponent] != value for exponent, value in group.items()):
        return None
    remainder = dict(coefficients)
    for exponent in group:
        del remainder[exponent]
    if not all(value >= 0 for value in remainder.values()):
        return None
    if remainder[(0, 0, 0)] != data["strict_lower_bound"]:
        return None

    positive_product = tuple(
        4 * second * value
        for value in multiply_univariate(
            (-1, 1),
            (Fraction(first) - Fraction(2 * third, 3), Fraction(third, 3)),
        )
    )
    square = multiply_univariate((second - fourth, fourth), (second - fourth, fourth))
    gap = tuple(positive_product[index] - square[index] for index in range(3))
    shifted = translate_univariate(gap, 2)
    assert shifted == data["shifted_gap"]
    assert all(value > 0 for value in shifted)
    return {
        "group": {str(exponent): fraction_text(value) for exponent, value in group.items()},
        "shifted_discriminant_gap": shifted,
        "strict_lower_bound": data["strict_lower_bound"],
    }


def fixed_minus_discriminant_layer(total: int):
    rows = []
    ordinary = 0
    discriminant = 0
    discrete_absorption = 0
    for minus in canonical_minus_patterns(total):
        for mask in product((0, 1), repeat=3):
            unselected = [index for index in range(3) if not mask[index]]
            for zero_size in range(len(unselected) + 1):
                for zero_tuple in combinations(unselected, zero_size):
                    zero = frozenset(zero_tuple)
                    positive = tuple(index for index in range(3) if index not in zero)
                    for order in permutations(positive):
                        coefficients, degrees = fixed_minus_coefficients(
                            minus, mask, zero, order
                        )
                        metadata = {
                            "minus": minus,
                            "mask": "".join(map(str, mask)),
                            "zero_coordinates": sorted(zero),
                            "positive_coordinate_order": order,
                            "degree_bounds": degrees,
                            "initial_fingerprint": coefficient_fingerprint(coefficients),
                        }
                        if all(value >= 0 for value in coefficients.values()):
                            constant = coefficients[(0,) * len(degrees)]
                            assert constant > 0
                            metadata.update({
                                "certificate": "product_Newton",
                                "constant": fraction_text(constant),
                            })
                            ordinary += 1
                        else:
                            certificates = [
                                (axis, discriminant_certificate(coefficients, axis))
                                for axis in range(len(degrees))
                            ]
                            certificates = [
                                (axis, certificate)
                                for axis, certificate in certificates
                                if certificate is not None
                            ]
                            if certificates:
                                axis, certificate = certificates[0]
                                metadata.update({
                                    "certificate": "strict_quadratic_discriminant",
                                    "gap_axis": axis,
                                    **certificate,
                                })
                                discriminant += 1
                            else:
                                assert not zero
                                assert order == (0, 1, 2)
                                if total == 7:
                                    assert minus == (0, 1, 6)
                                    certificate = gap7_discrete_absorption_certificate(
                                        coefficients, mask
                                    )
                                else:
                                    assert total == 8
                                    assert minus in {(0, 1, 7), (0, 2, 6)}
                                    certificate = gap8_discrete_absorption_certificate(
                                        coefficients, minus, mask
                                    )
                                assert certificate is not None
                                metadata.update({
                                    "certificate": "four_term_discrete_absorption",
                                    **certificate,
                                })
                                discrete_absorption += 1
                        rows.append(metadata)
    return {
        "total_minus": total,
        "minus_orbit_representatives": canonical_minus_patterns(total),
        "ordered_cells_checked": len(rows),
        "product_Newton_cells": ordinary,
        "strict_discriminant_cells": discriminant,
        "discrete_absorption_cells": discrete_absorption,
        "cells": rows,
    }


def verify_four_to_eight_minus_atom_theorem():
    """All-size layers four through eight, with two residual certificate types."""

    layers = [fixed_minus_discriminant_layer(total) for total in (4, 5, 6, 7, 8)]
    assert [layer["ordered_cells_checked"] for layer in layers] == [316, 395, 553, 632, 790]
    assert [layer["product_Newton_cells"] for layer in layers] == [308, 379, 534, 603, 745]
    assert [layer["strict_discriminant_cells"] for layer in layers] == [8, 16, 19, 27, 41]
    assert [layer["discrete_absorption_cells"] for layer in layers] == [0, 0, 0, 2, 4]
    return {
        "status": "PASS",
        "statement": (
            "T_a(k,j)>0 for sum(a) in {4,5,6,7,8}, every effective count k, "
            "and every admissible j"
        ),
        "discriminant_identity": (
            "P=P0+zQ1+binom(z,2)Q2+higher nonnegative shells; "
            "8*P0*Q2-(2*Q1-Q2)^2>0"
        ),
        "layers": layers,
    }


def f_polynomial(minus: Triple) -> int:
    s = sum(minus)
    p = minus[0]*minus[1] + minus[0]*minus[2] + minus[1]*minus[2]
    r = minus[0]*minus[1]*minus[2]
    return (
        15*s**3 + 5*s*s*p + 90*s*s - 10*s*p - 50*s*r + 3*s
        + 5*p*p - 183*p - 132*r - 108
    )


def positive_cell(name: str, dimensions: int, degrees: tuple[int, ...], mapper):
    def evaluator(point: tuple[int, ...]) -> Fraction:
        minus = mapper(point)
        actual = cleared_atom(minus, (1, 1, 1), (1, 1, 1))
        asserted = 9 * f_polynomial(minus)
        assert actual == asserted
        return actual

    values = {
        point: evaluator(point)
        for point in product(*(range(degree + 1) for degree in degrees))
    }
    coefficients = forward_difference_coefficients(values, degrees)
    verify_degree_bound(evaluator, degrees)
    assert all(value >= 0 for value in coefficients.values())
    assert coefficients[(0,) * dimensions] > 0
    return {"cell": name, "degree_bounds": degrees,
            **coefficient_fingerprint(coefficients)}


def verify_k111_full_mask_theorem():
    cells = [
        positive_cell(
            "one positive minus count at least 2", 1, (4,),
            lambda point: (0, 0, point[0] + 2),
        ),
        positive_cell(
            "two positive minus counts", 2, (8, 4),
            lambda point: (0, point[0] + 1, point[0] + point[1] + 1),
        ),
        positive_cell(
            "three positive minus counts", 3, (12, 8, 4),
            lambda point: (
                point[0] + 1,
                point[0] + point[1] + 1,
                point[0] + point[1] + point[2] + 1,
            ),
        ),
    ]
    assert cleared_atom((0, 0, 1), (1, 1, 1), (1, 1, 1)) == 0
    # The bare a=0 state lies outside the theorem and is genuinely negative.
    assert cleared_atom((0, 0, 0), (1, 1, 1), (1, 1, 1)) == -972
    return {
        "status": "PASS",
        "identity": "D*T=9*F(s,p,r), D=product_i(a_i+3)(a_i+4)",
        "statement": (
            "For k=j=(1,1,1) and sum(a)>0, T>=0; equality only at a "
            "permutation of (0,0,1)"
        ),
        "cells": cells,
    }


@cache
def raw_pm_quantities(minus: Triple, plus: Triple):
    states = tuple(bag_state((minus[i], 0, plus[i], 0)) for i in range(3))
    area = phi(states[0][1], states[1][1], states[2][1])
    return area, boundary_slack(states)


def raw_gzero_product(minus: Triple, plus: Triple) -> Fraction:
    answer = Fraction(1)
    for index in range(3):
        answer *= bag_state((minus[index], 0, plus[index], 0))[1][0]
    return answer


def raw_atom(minus: Triple, plus: Triple, selection: Triple) -> Fraction:
    area, slack = raw_pm_quantities(minus, plus)
    answer = slack
    for index in range(3):
        if not selection[index]:
            continue
        previous = list(plus)
        previous[index] -= 1
        previous_area, _ = raw_pm_quantities(minus, tuple(previous))
        answer += selection[index] * (area - previous_area)
    return answer


def verify_normalization_crosscheck(max_total: int = 7):
    # Regression states distinguish raw integrals, probability-normalized
    # atoms, and the incorrect formula that omits the predecessor mass.
    minus, plus = (0, 0, 1), (1, 1, 1)
    area, slack = normalized_quantities(minus, plus)
    naive = slack
    for index in range(3):
        previous = tuple(plus[i] - (i == index) for i in range(3))
        naive += area - normalized_quantities(minus, previous)[0]
    assert naive == Fraction(127, 48)
    assert normalized_atom(minus, plus, (1, 1, 1)) == 0
    minus = (3, 3, 3)
    raw = raw_atom(minus, plus, (1, 1, 1))
    mass = raw_gzero_product(minus, plus)
    assert raw == Fraction(3213, 4096) and mass == Fraction(343, 512)
    assert raw / mass == normalized_atom(minus, plus, (1, 1, 1)) == Fraction(459, 392)
    checked = 0
    for total in range(1, max_total + 1):
        for values in weak_compositions(total, 6):
            minus = values[:3]
            plus = values[3:]
            if sum(minus) == 0:
                continue
            for mask in product((0, 1), repeat=3):
                if any(mask[i] and plus[i] == 0 for i in range(3)):
                    continue
                selection = tuple(plus[i] if mask[i] else 0 for i in range(3))
                left = raw_atom(minus, plus, selection) / raw_gzero_product(minus, plus)
                right = normalized_atom(minus, plus, mask)
                assert left == right
                checked += 1
    return {
        "status": "PASS", "states_checked": checked, "max_total": max_total,
        "mass_ratio": "Z(a,k-1)/Z(a,k)=(a+k+1)/(2k-1)",
        "zero_orbit_correct_atom": "0", "omitted_mass_ratio_value": str(naive),
        "raw_regression_atom": str(raw), "common_mass": str(mass),
        "normalized_regression_atom": str(raw / mass),
    }


def bounded_generalized_atom_scan(max_total: int = 12):
    checked = 0
    minimum = None
    zeros = set()
    for total in range(1, max_total + 1):
        for values in weak_compositions(total, 6):
            minus = values[:3]
            plus = values[3:]
            if sum(minus) == 0:
                continue
            for mask in product((0, 1), repeat=3):
                if any(mask[i] and plus[i] == 0 for i in range(3)):
                    continue
                value = normalized_atom(minus, plus, mask)
                assert value >= 0
                if value == 0:
                    vertices = tuple(sorted((minus[i], plus[i], mask[i]) for i in range(3)))
                    zeros.add(vertices)
                if minimum is None or value < minimum[0]:
                    minimum = (value, minus, plus, mask)
                checked += 1
    expected_zero = tuple(sorted(((0, 1, 1), (0, 1, 1), (1, 1, 1))))
    assert zeros == {expected_zero}
    assert minimum is not None
    return {
        "status": "PASS_BOUNDED_EVIDENCE_ONLY",
        "max_total_sum_a_plus_k": max_total,
        "states_checked": checked,
        "zero_orbits": [[list(vertex) for vertex in expected_zero]],
        "minimum": {
            "value": fraction_text(minimum[0]),
            "minus": minimum[1],
            "plus": minimum[2],
            "mask": minimum[3],
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).with_name("triangle_small_atoms_summary.json"),
    )
    parser.add_argument("--scan-total", type=int, default=12)
    args = parser.parse_args()
    report = {
        "verifier": "verify_triangle_small_atoms.py",
        "arithmetic": "exact fractions.Fraction; no floating point or CAS",
        "normalization_crosscheck": verify_normalization_crosscheck(),
        "one_minus_all_size_theorem": verify_one_minus_atom_theorem(),
        "two_and_three_minus_all_size_theorem": (
            verify_two_and_three_minus_atom_theorem()
        ),
        "four_to_eight_minus_all_size_theorem": (
            verify_four_to_eight_minus_atom_theorem()
        ),
        "k111_full_mask_all_size_theorem": verify_k111_full_mask_theorem(),
        "generalized_atom_scan": bounded_generalized_atom_scan(args.scan_total),
        "scope_boundary": (
            "The generalized atom for nine or more minus components at unequal "
            "effective counts is outside this coefficient verifier; it is "
            "covered by verify_triangle_mixed_closure.py."
        ),
        "overall_status": "PASS",
    }
    encoded = json.dumps(report, indent=2, default=fraction_text)
    args.output.write_text(encoded + "\n", encoding="utf-8")
    print(encoded)


if __name__ == "__main__":
    main()
