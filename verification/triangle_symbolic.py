#!/usr/bin/env python3
"""Sparse exact polynomial operations for the triangle atom verifiers.

The domain ``sum(a)>=4`` is split into six disjoint ordered-minus charts.
Every admissible effective-plus vector is split by zero support and weak
order.  All arithmetic is exact and sparse; no CAS is used.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, prod

from triangle_atom_polynomial import cleared_edge_atom
from verify_triangle_boundary import (
    MultiPoly,
    multi_add,
    multi_multiply,
    multi_power,
    multi_scale,
)


Triple = tuple[int, int, int]
ZERO6 = (0,) * 6
ONE6: MultiPoly = {ZERO6: Fraction(1)}


def constant(value: int | Fraction) -> MultiPoly:
    value = Fraction(value)
    return {} if not value else {ZERO6: value}


def variable(index: int) -> MultiPoly:
    exponent = [0] * 6
    exponent[index] = 1
    return {tuple(exponent): Fraction(1)}


VARIABLES = tuple(variable(index) for index in range(6))


def add_many(*polys: MultiPoly) -> MultiPoly:
    result: MultiPoly = {}
    for polynomial in polys:
        result = multi_add(result, polynomial)
    return result


def multiply_many(*polys: MultiPoly) -> MultiPoly:
    result = ONE6
    for polynomial in polys:
        result = multi_multiply(result, polynomial)
    return result


def phi_poly(
    left: tuple[MultiPoly, MultiPoly, MultiPoly],
    middle: tuple[MultiPoly, MultiPoly, MultiPoly],
    right: tuple[MultiPoly, MultiPoly, MultiPoly],
) -> MultiPoly:
    u0, u1, u2 = left
    v0, v1, v2 = middle
    w0, w1, w2 = right
    result = multi_scale(multiply_many(u0, v0, w0), Fraction(3, 4))
    for term in (
        multiply_many(u0, v1, w1),
        multiply_many(v0, u1, w1),
        multiply_many(w0, u1, v1),
    ):
        result = multi_add(result, term, Fraction(-1, 2))
    for term in (
        multiply_many(u0, v2, w2),
        multiply_many(v0, u2, w2),
        multiply_many(w0, u2, v2),
    ):
        result = multi_add(result, term, Fraction(-1, 4))
    for term in (
        multiply_many(u1, v1, w2),
        multiply_many(u1, w1, v2),
        multiply_many(v1, w1, u2),
    ):
        result = multi_add(result, term, Fraction(1, 2))
    return result


def local_data(index: int):
    minus = VARIABLES[index]
    plus = VARIABLES[index + 3]
    nu = add_many(minus, plus, constant(2))
    delta = add_many(plus, multi_scale(minus, -1), constant(-1))
    denominator = multi_multiply(nu, add_many(nu, constant(1)))
    first = multi_multiply(delta, add_many(nu, constant(1)))
    second = multi_add(
        multi_scale(multi_power(delta, 2), 2),
        multi_multiply(nu, add_many(nu, constant(-1))),
        Fraction(-1),
    )
    state = (denominator, first, second)
    derivative = (
        {},
        add_many(denominator, first),
        add_many(
            multi_scale(denominator, 2),
            multi_scale(first, 4),
            multi_scale(second, 2),
        ),
    )
    selected_denominator = add_many(multi_scale(plus, 2), constant(-1))
    selected = (
        multiply_many(
            plus,
            add_many(plus, multi_scale(minus, -1), constant(-2)),
            denominator,
        ),
        multi_multiply(
            plus,
            add_many(
                multiply_many(first, selected_denominator),
                multi_scale(multiply_many(denominator, selected_denominator), -1),
                multi_multiply(denominator, add_many(nu, constant(-1))),
            ),
        ),
        multi_multiply(
            plus,
            add_many(
                multiply_many(second, selected_denominator),
                multi_scale(multiply_many(first, selected_denominator), -2),
                multi_scale(multiply_many(denominator, selected_denominator), 2),
                multi_scale(
                    multi_multiply(denominator, add_many(nu, constant(-1))),
                    -1,
                ),
            ),
        ),
    )
    return state, derivative, selected_denominator, selected


@cache
def edge_polynomial(mask: Triple) -> MultiPoly:
    data = [local_data(index) for index in range(3)]
    states = [item[0] for item in data]
    derivatives = [item[1] for item in data]
    selected_denominators = [item[2] for item in data]
    selected_vectors = [item[3] for item in data]
    area = phi_poly(states[0], states[1], states[2])
    gamma = multi_scale(area, 4)
    for index in range(3):
        others = [states[other] for other in range(3) if other != index]
        gamma = multi_add(
            gamma,
            phi_poly(derivatives[index], others[0], others[1]),
            Fraction(-1),
        )

    count_coefficient = constant(-9)
    for index in range(3):
        count_coefficient = add_many(
            count_coefficient,
            multi_scale(VARIABLES[index], 4),
            VARIABLES[index + 3],
        )
    selected_product = multiply_many(
        *(
            selected_denominators[index]
            for index in range(3)
            if mask[index]
        )
    )
    result = multiply_many(
        add_many(multi_multiply(count_coefficient, area), multi_scale(gamma, 3)),
        selected_product,
    )
    for index in range(3):
        if not mask[index]:
            continue
        others = [states[other] for other in range(3) if other != index]
        charge = phi_poly(selected_vectors[index], others[0], others[1])
        result = multi_add(
            result,
            multi_scale(
                multiply_many(
                    charge,
                    *(
                        selected_denominators[other]
                        for other in range(3)
                        if mask[other] and other != index
                    ),
                ),
                3,
            ),
        )
    assert all(value.denominator == 1 for value in result.values())
    return result


def evaluate(polynomial: MultiPoly, point: tuple[int, ...]) -> Fraction:
    return sum(
        coefficient
        * prod(point[index] ** exponent[index] for index in range(6))
        for exponent, coefficient in polynomial.items()
    )


def substitute6(polynomial: MultiPoly, replacements: tuple[MultiPoly, ...]) -> MultiPoly:
    result: MultiPoly = {}
    for exponent, coefficient in polynomial.items():
        term: MultiPoly = {ZERO6: coefficient}
        for index, power in enumerate(exponent):
            if not power:
                continue
            if not replacements[index]:
                term = {}
                break
            term = multi_multiply(term, multi_power(replacements[index], power))
        result = multi_add(result, term)
    return result


@cache
def power_newton(degree: int) -> tuple[int, ...]:
    """Coefficients of x^degree in the basis binom(x,r)."""

    return tuple(
        sum((-1) ** (order - value) * comb(order, value) * value**degree
            for value in range(order + 1))
        for order in range(degree + 1)
    )


def to_newton(polynomial: MultiPoly) -> MultiPoly:
    result = dict(polynomial)
    for axis in range(6):
        transformed: MultiPoly = {}
        for exponent, coefficient in result.items():
            for order, weight in enumerate(power_newton(exponent[axis])):
                if not weight:
                    continue
                target = list(exponent)
                target[axis] = order
                key = tuple(target)
                transformed[key] = transformed.get(key, Fraction(0)) + coefficient * weight
        result = {exponent: value for exponent, value in transformed.items() if value}
    return result


def multiply_one_plus_sum_newton(coefficients: MultiPoly) -> MultiPoly:
    """Multiply a Newton-basis table by 1+sum(x_i), exactly."""

    result = dict(coefficients)
    for exponent, coefficient in coefficients.items():
        for axis in range(6):
            if exponent[axis]:
                result[exponent] = (
                    result.get(exponent, Fraction(0))
                    + exponent[axis] * coefficient
                )
            target = list(exponent)
            target[axis] += 1
            key = tuple(target)
            result[key] = result.get(key, Fraction(0)) + (exponent[axis] + 1) * coefficient
    return {exponent: value for exponent, value in result.items() if value}


def multiplier_certificate(coefficients: MultiPoly, maximum_power: int) -> tuple[int | None, MultiPoly]:
    current = coefficients
    for power in range(maximum_power + 1):
        if all(value >= 0 for value in current.values()):
            return power, current
        current = multiply_one_plus_sum_newton(current)
    return None, current


def chart_variable(index: int) -> MultiPoly:
    return VARIABLES[index]


def linear_replacement(constant_term: int, *terms: tuple[int, int]) -> MultiPoly:
    result = constant(constant_term)
    for index, coefficient in terms:
        result = multi_add(result, multi_scale(chart_variable(index), coefficient))
    return result


MINUS_CHARTS = (
    (
        "x>=2",
        (2, ((0, 1),)),
        (2, ((0, 1), (1, 1))),
        (2, ((0, 1), (1, 1), (2, 1))),
    ),
    (
        "x=1,y>=1",
        (1, ()),
        (2, ((0, 1),)),
        (2, ((0, 1), (1, 1))),
    ),
    ("x=1,y=0,z>=1", (1, ()), (1, ()), (2, ((0, 1),))),
    ("x=0,y>=2", (0, ()), (2, ((0, 1),)), (2, ((0, 1), (1, 1)))),
    ("x=0,y=1,z>=2", (0, ()), (1, ()), (3, ((0, 1),))),
    ("x=0,y=0,z>=4", (0, ()), (0, ()), (4, ((0, 1),))),
)


def unpack_linear(spec) -> MultiPoly:
    constant_term, terms = spec
    return linear_replacement(constant_term, *terms)


def plus_replacements(mask: Triple, zero: frozenset[int], order: tuple[int, ...]):
    replacements = [constant(0) for _ in range(3)]
    running = constant(1)
    for position, index in enumerate(order):
        running = multi_add(running, chart_variable(3 + position))
        replacements[index] = running
    return tuple(replacements)


def scan(mask_filter: str | None = None, maximum_power: int = 0) -> dict[str, object]:
    rows = []
    crosschecks = 0
    for mask in product((0, 1), repeat=3):
        mask_text = "".join(map(str, mask))
        if mask_filter is not None and mask_text != mask_filter:
            continue
        original = edge_polynomial(mask)
        for name, *minus_specs in MINUS_CHARTS:
            minus_replacements = tuple(unpack_linear(spec) for spec in minus_specs)
            unselected = [index for index in range(3) if not mask[index]]
            for zero_size in range(len(unselected) + 1):
                for zero_tuple in combinations(unselected, zero_size):
                    zero = frozenset(zero_tuple)
                    positive = tuple(index for index in range(3) if index not in zero)
                    for order in permutations(positive):
                        plus = plus_replacements(mask, zero, order)
                        replacements = minus_replacements + plus
                        substituted = substitute6(original, replacements)
                        coefficients = to_newton(substituted)
                        certificate_power, multiplied = multiplier_certificate(
                            coefficients, maximum_power
                        )
                        negatives = [
                            (exponent, value)
                            for exponent, value in multiplied.items()
                            if value < 0
                        ]
                        origin = tuple(
                            int(evaluate(replacement, ZERO6)) for replacement in replacements
                        )
                        assert evaluate(original, origin) == cleared_edge_atom(
                            origin[:3], origin[3:], mask
                        )
                        crosschecks += 1
                        rows.append({
                            "mask": mask_text,
                            "minus_chart": name,
                            "zero": sorted(zero),
                            "plus_order": order,
                            "terms": len(coefficients),
                            "multiplier_power": certificate_power,
                            "negative_count": len(negatives),
                            "constant": str(coefficients.get(ZERO6, 0)),
                            "negative_samples": [
                                {"exponent": exponent, "coefficient": str(value)}
                                for exponent, value in negatives[:6]
                            ],
                        })
    return {
        "rows": len(rows),
        "crosschecks": crosschecks,
        "positive_rows": sum(row["multiplier_power"] is not None for row in rows),
        "negative_rows": sum(row["multiplier_power"] is None for row in rows),
        "failures": [row for row in rows if row["negative_count"]][:30],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mask")
    parser.add_argument("--multiplier-power", type=int, default=0)
    args = parser.parse_args()
    print(json.dumps(scan(args.mask, args.multiplier_power), indent=2))


if __name__ == "__main__":
    main()
