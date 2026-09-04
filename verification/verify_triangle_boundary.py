#!/usr/bin/env python3
"""Exact verifier for the three-vertex triangle boundary reduction.

This script uses only :class:`fractions.Fraction`.  It verifies

1. the four-real-state trilinear reduction for arbitrary polynomial bags;
2. the complete endpoint-cone enumeration through seven attached components;
3. the arbitrary plus/minus Jacobi subcone;
4. the arbitrary plus/leaf subcone by Boolean summation by parts and exact
   positive-coefficient certificates; and
5. two precise obstructions to naive local-PSD/scalar-monotonicity proofs.

The four real local coordinates are the first three cosine coefficients of
``(1-x)P(x)`` and the extra scalar ``integral P``.  The latter is needed when
the radial derivative deletes the cycle-vertex factor ``1-x``.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import permutations
from math import comb
from pathlib import Path
from typing import Iterator


Poly = tuple[Fraction, ...]
MultiPoly = dict[tuple[int, ...], Fraction]
Vector3 = tuple[Fraction, Fraction, Fraction]
Counts = tuple[int, int, int, int]

ZERO: Poly = (Fraction(0),)
ONE: Poly = (Fraction(1),)


def trim(poly: list[Fraction] | tuple[Fraction, ...]) -> Poly:
    values = list(poly)
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values)


def poly_add(left: Poly, right: Poly) -> Poly:
    out = [Fraction(0)] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] += value
    for index, value in enumerate(right):
        out[index] += value
    return trim(out)


def poly_scale(poly: Poly, scalar: Fraction | int) -> Poly:
    return trim([Fraction(scalar) * value for value in poly])


def poly_multiply(left: Poly, right: Poly) -> Poly:
    out = [Fraction(0)] * (len(left) + len(right) - 1)
    for i, x_value in enumerate(left):
        for j, y_value in enumerate(right):
            out[i + j] += x_value * y_value
    return trim(out)


def poly_power(poly: Poly, exponent: int) -> Poly:
    out = ONE
    factor = poly
    power = exponent
    while power:
        if power & 1:
            out = poly_multiply(out, factor)
        factor = poly_multiply(factor, factor)
        power //= 2
    return out


def poly_derivative(poly: Poly) -> Poly:
    if len(poly) == 1:
        return ZERO
    return trim([Fraction(index) * poly[index] for index in range(1, len(poly))])


def arcsine_moment(degree: int) -> Fraction:
    if degree % 2:
        return Fraction(0)
    half = degree // 2
    return Fraction(comb(2 * half, half), 4**half)


def integrate(poly: Poly) -> Fraction:
    return sum(
        (coefficient * arcsine_moment(degree)
         for degree, coefficient in enumerate(poly)),
        Fraction(0),
    )


CHEBYSHEV: tuple[Poly, ...] = (
    (Fraction(1),),
    (Fraction(0), Fraction(1)),
    (Fraction(-1), Fraction(0), Fraction(2)),
)


def cosine_moment(poly: Poly, order: int) -> Fraction:
    return integrate(poly_multiply(poly, CHEBYSHEV[order]))


def fraction_text(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def multi_add(left: MultiPoly, right: MultiPoly, scale: Fraction = Fraction(1)) -> MultiPoly:
    out = dict(left)
    for exponent, coefficient in right.items():
        out[exponent] = out.get(exponent, Fraction(0)) + scale * coefficient
        if out[exponent] == 0:
            del out[exponent]
    return out


def multi_multiply(left: MultiPoly, right: MultiPoly) -> MultiPoly:
    out: MultiPoly = {}
    for left_exponent, left_value in left.items():
        for right_exponent, right_value in right.items():
            exponent = tuple(
                left_exponent[index] + right_exponent[index]
                for index in range(len(left_exponent))
            )
            out[exponent] = out.get(exponent, Fraction(0)) + left_value * right_value
    return {exponent: value for exponent, value in out.items() if value}


def multi_scale(poly: MultiPoly, scalar: Fraction | int) -> MultiPoly:
    scalar = Fraction(scalar)
    return {
        exponent: scalar * coefficient
        for exponent, coefficient in poly.items()
        if scalar * coefficient
    }


def multi_power(poly: MultiPoly, exponent: int) -> MultiPoly:
    assert exponent >= 0
    variable_count = len(next(iter(poly))) if poly else 3
    out: MultiPoly = {(0,) * variable_count: Fraction(1)}
    factor = poly
    power = exponent
    while power:
        if power & 1:
            out = multi_multiply(out, factor)
        factor = multi_multiply(factor, factor)
        power //= 2
    return out


def multi_substitute(poly: MultiPoly, replacements: tuple[MultiPoly, ...]) -> MultiPoly:
    """Substitute sparse polynomials for all variables of ``poly``."""

    zero = (0,) * len(replacements)
    out: MultiPoly = {}
    for exponent, coefficient in poly.items():
        term: MultiPoly = {zero: coefficient}
        for index, power in enumerate(exponent):
            term = multi_multiply(term, multi_power(replacements[index], power))
        out = multi_add(out, term)
    return out


def radial_triangle_kernels() -> tuple[MultiPoly, MultiPoly]:
    """Return ``W_1`` and ``-dW_r/dr|_1`` in the three x variables."""

    one4 = (0, 0, 0, 0)
    vertices: MultiPoly = {one4: Fraction(1)}
    for vertex in range(3):
        exponent = [1, 0, 0, 0]
        exponent[vertex + 1] = 1
        vertices = multi_multiply(
            vertices,
            {one4: Fraction(1), tuple(exponent): Fraction(-1)},
        )

    cosine_edges: MultiPoly = {one4: Fraction(1)}
    for left, right in ((0, 1), (1, 2), (2, 0)):
        exponent = [1, 0, 0, 0]
        exponent[left + 1] += 1
        exponent[right + 1] += 1
        cosine_edges = multi_multiply(
            cosine_edges,
            {one4: Fraction(1), tuple(exponent): Fraction(-1)},
        )

    sine_cycle: MultiPoly = {(3, 0, 0, 0): Fraction(1)}
    for vertex in range(3):
        exponent = [0, 0, 0, 0]
        exponent[vertex + 1] = 2
        sine_cycle = multi_multiply(
            sine_cycle,
            {one4: Fraction(1), tuple(exponent): Fraction(-1)},
        )

    edge_kernel = multi_add(cosine_edges, sine_cycle, Fraction(-1))
    radial_kernel = multi_multiply(vertices, edge_kernel)

    value: MultiPoly = {}
    derivative: MultiPoly = {}
    for (radial_degree, *space_exponent), coefficient in radial_kernel.items():
        exponent = tuple(space_exponent)
        value[exponent] = value.get(exponent, Fraction(0)) + coefficient
        derivative[exponent] = (
            derivative.get(exponent, Fraction(0))
            - radial_degree * coefficient
        )
    return value, derivative


def direct_monomial_integral(
    kernel: MultiPoly,
    degrees: tuple[int, int, int],
) -> Fraction:
    return sum(
        coefficient
        * arcsine_moment(exponent[0] + degrees[0])
        * arcsine_moment(exponent[1] + degrees[1])
        * arcsine_moment(exponent[2] + degrees[2])
        for exponent, coefficient in kernel.items()
    )


def phi(left: Vector3, middle: Vector3, right: Vector3) -> Fraction:
    u0, u1, u2 = left
    v0, v1, v2 = middle
    w0, w1, w2 = right
    return (
        Fraction(3, 4) * u0 * v0 * w0
        - Fraction(1, 2) * (u0 * v1 * w1 + v0 * u1 * w1 + w0 * u1 * v1)
        - Fraction(1, 4) * (u0 * v2 * w2 + v0 * u2 * w2 + w0 * u2 * v2)
        + Fraction(1, 2) * (u1 * v1 * w2 + u1 * w1 * v2 + v1 * w1 * u2)
    )


def psi(left: Vector3, middle: Vector3, right: Vector3) -> Fraction:
    u0, u1, u2 = left
    v0, v1, v2 = middle
    w0, w1, w2 = right
    return (
        Fraction(3, 4) * u0 * v0 * w0
        + Fraction(3, 4) * (u0 * v2 * w2 + v0 * u2 * w2 + w0 * u2 * v2)
        - (u1 * v1 * w2 + u1 * w1 * v2 + v1 * w1 * u2)
    )


def monomial_boundary_state(degree: int) -> tuple[Fraction, Vector3, Vector3]:
    poly = (Fraction(0),) * degree + (Fraction(1),)
    p_zero = integrate(poly)
    weighted = poly_multiply((Fraction(1), Fraction(-1)), poly)
    g = tuple(cosine_moment(weighted, order) for order in range(3))
    q = (
        p_zero - g[0],
        p_zero - g[0] - g[1],
        p_zero - 2 * g[0] - 2 * g[1] - g[2],
    )
    return p_zero, g, q


def verify_trilinear_reduction() -> dict[str, object]:
    value_kernel, radial_kernel = radial_triangle_kernels()
    checked = 0
    states = [monomial_boundary_state(degree) for degree in range(4)]
    for left_degree in range(4):
        for middle_degree in range(4):
            for right_degree in range(4):
                degrees = (left_degree, middle_degree, right_degree)
                direct_a = direct_monomial_integral(value_kernel, degrees)
                direct_b = direct_monomial_integral(radial_kernel, degrees)
                left = states[left_degree]
                middle = states[middle_degree]
                right = states[right_degree]
                transfer_a = phi(left[1], middle[1], right[1])
                transfer_b = (
                    psi(left[1], middle[1], right[1])
                    + phi(left[2], middle[1], right[1])
                    + phi(middle[2], left[1], right[1])
                    + phi(right[2], left[1], middle[1])
                )
                assert direct_a == transfer_a
                assert direct_b == transfer_b
                checked += 1
    return {
        "status": "PASS",
        "monomial_triples_checked": checked,
        "degrees_per_bag": "0..3",
        "value_kernel_terms": len(value_kernel),
        "radial_kernel_terms": len(radial_kernel),
    }


# Each endpoint type is (h, least residual e).
ENDPOINT_TYPES: tuple[tuple[Poly, Poly], ...] = (
    ((Fraction(1), Fraction(-1)), (Fraction(2), Fraction(-2))),
    (
        (Fraction(1), Fraction(1, 3)),
        (Fraction(2, 3), Fraction(2, 3)),
    ),
    ((Fraction(1), Fraction(1)), (Fraction(1), Fraction(1))),
    (
        (Fraction(1), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(1)),
    ),
)
TYPE_LABELS = ("minus", "one_third", "plus", "leaf")


def bag_state(counts: Counts) -> tuple[Fraction, Vector3, Vector3]:
    powers = [
        poly_power(ENDPOINT_TYPES[index][0], count)
        for index, count in enumerate(counts)
    ]
    bag = ONE
    for power in powers:
        bag = poly_multiply(bag, power)

    residual = ZERO
    for index, count in enumerate(counts):
        if not count:
            continue
        other = poly_power(ENDPOINT_TYPES[index][0], count - 1)
        for other_index, power in enumerate(powers):
            if other_index != index:
                other = poly_multiply(other, power)
        contribution = poly_multiply(ENDPOINT_TYPES[index][1], other)
        residual = poly_add(residual, poly_scale(contribution, count))

    radial_gap = poly_add(
        residual,
        poly_multiply(
            (Fraction(1), Fraction(1)),
            poly_derivative(bag),
        ),
    )
    p_zero = integrate(bag)
    vertex_weight = (Fraction(1), Fraction(-1))
    weighted_bag = poly_multiply(vertex_weight, bag)
    weighted_gap = poly_multiply(vertex_weight, radial_gap)
    g = tuple(cosine_moment(weighted_bag, order) for order in range(3))
    n = tuple(cosine_moment(weighted_gap, order) for order in range(3))
    return p_zero, g, n


def q_vector(state: tuple[Fraction, Vector3, Vector3]) -> Vector3:
    p_zero, g, _ = state
    return (
        p_zero - g[0],
        p_zero - g[0] - g[1],
        p_zero - 2 * g[0] - 2 * g[1] - g[2],
    )


def boundary_slack(
    states: tuple[
        tuple[Fraction, Vector3, Vector3],
        tuple[Fraction, Vector3, Vector3],
        tuple[Fraction, Vector3, Vector3],
    ],
) -> Fraction:
    g = (states[0][1], states[1][1], states[2][1])
    n = (states[0][2], states[1][2], states[2][2])
    q = (q_vector(states[0]), q_vector(states[1]), q_vector(states[2]))
    result = 4 * phi(g[0], g[1], g[2]) - psi(g[0], g[1], g[2])
    result += phi(tuple(n[0][k] - q[0][k] for k in range(3)), g[1], g[2])
    result += phi(tuple(n[1][k] - q[1][k] for k in range(3)), g[0], g[2])
    result += phi(tuple(n[2][k] - q[2][k] for k in range(3)), g[0], g[1])
    return result


def weak_compositions(total: int, parts: int, prefix: tuple[int, ...] = ()) -> Iterator[tuple[int, ...]]:
    if parts == 1:
        yield prefix + (total,)
        return
    for first in range(total + 1):
        yield from weak_compositions(total - first, parts - 1, prefix + (first,))


def verify_corner_enumeration(max_total: int = 7) -> dict[str, object]:
    cache: dict[Counts, tuple[Fraction, Vector3, Vector3]] = {}

    def state(counts: Counts) -> tuple[Fraction, Vector3, Vector3]:
        if counts not in cache:
            cache[counts] = bag_state(counts)
        return cache[counts]

    expected_values = (
        Fraction(0),
        Fraction(3, 16),
        Fraction(69, 256),
        Fraction(15, 64),
        Fraction(71, 256),
        Fraction(145, 512),
        Fraction(313, 1024),
        Fraction(69, 256),
    )
    expected_configurations: tuple[tuple[Counts, Counts, Counts], ...] = (
        ((0, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0)),
        ((0, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 1)),
        ((0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 0, 1)),
        ((0, 0, 1, 0), (0, 0, 1, 0), (0, 0, 1, 0)),
        ((0, 0, 1, 0), (0, 0, 1, 0), (0, 0, 1, 1)),
        ((0, 0, 1, 0), (0, 0, 1, 0), (1, 0, 2, 0)),
        ((0, 0, 1, 0), (0, 0, 1, 0), (1, 0, 1, 2)),
        ((0, 0, 1, 0), (1, 0, 2, 0), (1, 0, 2, 0)),
    )

    rows: list[dict[str, object]] = []
    checked = 0
    for total in range(max_total + 1):
        minimum: Fraction | None = None
        minimizer: tuple[Counts, Counts, Counts] | None = None
        configurations_at_minimum = 0
        for composition in weak_compositions(total, 12):
            bags = (
                tuple(composition[0:4]),
                tuple(composition[4:8]),
                tuple(composition[8:12]),
            )
            # The slack is symmetric in the three triangle vertices.
            if not (bags[0] <= bags[1] <= bags[2]):
                continue
            value = boundary_slack((state(bags[0]), state(bags[1]), state(bags[2])))
            checked += 1
            if minimum is None or value < minimum:
                minimum = value
                minimizer = bags
                configurations_at_minimum = 1
            elif value == minimum:
                configurations_at_minimum += 1

        assert minimum == expected_values[total]
        assert minimizer == expected_configurations[total]
        rows.append(
            {
                "total_components": total,
                "minimum_slack": fraction_text(minimum),
                "canonical_minimizer": [list(counts) for counts in minimizer],
                "canonical_configurations_at_minimum": configurations_at_minimum,
            }
        )

    reduced_checked = 0
    for total in range(max_total + 1):
        for counts in weak_compositions(total, 9):
            if counts[:3] <= counts[3:6] <= counts[6:]:
                reduced_checked += 1
    if max_total == 7:
        assert checked == 9045 and reduced_checked == 2134
    return {
        "status": "PASS",
        "type_order": list(TYPE_LABELS),
        "enumerated_count_coordinates": 12,
        "reduced_count_coordinates": 9,
        "reduced_canonical_configurations_checked": reduced_checked,
        "max_total_components": max_total,
        "canonical_configurations_checked": checked,
        "distinct_local_bags_cached": len(cache),
        "minima": rows,
    }


def elementary_symmetric(a: int, b: int, c: int) -> tuple[Fraction, Fraction, Fraction]:
    return Fraction(a + b + c), Fraction(a * b + a * c + b * c), Fraction(a * b * c)


def pure_minus_polynomial(a: int, b: int, c: int) -> Fraction:
    s, p, r = elementary_symmetric(a, b, c)
    return (
        2 * s * s * p - p * p - 9 * s * r
        + 6 * s**3 - 5 * s * p - 12 * r
        + 30 * s * s - 27 * p + 36 * s
    )


def pure_plus_polynomial(a: int, b: int, c: int) -> Fraction:
    s, p, r = elementary_symmetric(a, b, c)
    return (
        s * s * p + p * p - 10 * s * r
        + s**3 + 4 * s * p - 36 * r
        + 5 * (s * s - p) + 3 * s
    )


def normalized_pure_minus_state(count: int) -> tuple[Fraction, Vector3, Vector3]:
    a = Fraction(count)
    p_zero = (a + 1) / (2 * a + 1)
    g = (
        Fraction(1),
        -(a + 1) / (a + 2),
        a * (a + 1) / ((a + 2) * (a + 3)),
    )
    r1 = -a / (a + 1)
    r2 = a * (a - 1) / ((a + 1) * (a + 2))
    r3 = -a * (a - 1) * (a - 2) / ((a + 1) * (a + 2) * (a + 3))
    scale = (a + 1) / (2 * a + 1)
    n = (
        a * scale * (1 - 3 * r1),
        a * scale * (r1 - Fraction(3, 2) * (1 + r2)),
        a * scale * (r2 - Fraction(3, 2) * (r1 + r3)),
    )
    return p_zero, g, n


def normalized_pure_plus_state(count: int) -> tuple[Fraction, Vector3, Vector3]:
    a = Fraction(count)
    p_zero = a + 1
    g = (
        Fraction(1),
        (a - 1) / (a + 2),
        a * (a - 7) / ((a + 2) * (a + 3)),
    )
    n = tuple(2 * a * value for value in g)
    return p_zero, g, n


def pure_identity_value(
    counts: tuple[int, int, int],
    state_function,
) -> Fraction:
    states = tuple(state_function(count) for count in counts)
    return boundary_slack(states)  # The g_0 coordinates have been normalized to one.


def verify_pure_families(interpolation_degree: int = 6) -> dict[str, object]:
    checked = 0
    for a in range(interpolation_degree + 1):
        for b in range(interpolation_degree + 1):
            for c in range(interpolation_degree + 1):
                denominator = (
                    (a + 2) * (a + 3)
                    * (b + 2) * (b + 3)
                    * (c + 2) * (c + 3)
                )
                minus_value = pure_identity_value((a, b, c), normalized_pure_minus_state)
                plus_value = pure_identity_value((a, b, c), normalized_pure_plus_state)
                assert minus_value == Fraction(3) * pure_minus_polynomial(a, b, c) / denominator
                assert plus_value == Fraction(45) * pure_plus_polynomial(a, b, c) / denominator
                checked += 1

    # The displayed homogeneous-block estimates certify strict positivity for s>0.
    # For P_-: p<=s^2/3, sp>=9r, r<=s^3/27.
    # For P_+: s^2p>=9sr, p^2>=3sr, sp>=9r.
    for a in range(20):
        for b in range(20):
            for c in range(20):
                if a + b + c:
                    assert pure_minus_polynomial(a, b, c) > 0
                    assert pure_plus_polynomial(a, b, c) > 0

    return {
        "status": "PASS",
        "exact_interpolation_grid": f"0..{interpolation_degree} in each multiplicity",
        "grid_triples_checked_per_family": checked,
        "per_variable_degree_bound": interpolation_degree,
        "minus_identity": "normalized_slack = 3*P_minus/prod_v((v+2)(v+3))",
        "minus_polynomial": (
            "2*s^2*p-p^2-9*s*r + 6*s^3-5*s*p-12*r "
            "+ 30*s^2-27*p+36*s"
        ),
        "plus_identity": "normalized_slack = 45*P_plus/prod_v((v+2)(v+3))",
        "plus_polynomial": (
            "s^2*p+p^2-10*s*r + s^3+4*s*p-36*r "
            "+ 5*(s^2-p)+3*s"
        ),
        "variables": "s=a+b+c, p=ab+ac+bc, r=abc",
        "positivity": "strict for a+b+c>0",
    }


def pure_plus_g_zero(count: int) -> Fraction:
    return Fraction(comb(2 * count, count), 2**count * (count + 1))


def raw_pure_plus_quantities(counts: tuple[int, int, int]) -> tuple[Fraction, Fraction]:
    states = tuple(normalized_pure_plus_state(count) for count in counts)
    scale = (
        pure_plus_g_zero(counts[0])
        * pure_plus_g_zero(counts[1])
        * pure_plus_g_zero(counts[2])
    )
    area = phi(states[0][1], states[1][1], states[2][1]) * scale
    slack = boundary_slack(states) * scale
    return area, slack


def plus_leaf_binomial_slack(
    plus_counts: tuple[int, int, int],
    leaf_counts: tuple[int, int, int],
) -> Fraction:
    """Evaluate the exact binomial reduction to pure-plus bags."""

    total = Fraction(0)
    denominator = 2 ** sum(leaf_counts)
    for left in range(leaf_counts[0] + 1):
        for middle in range(leaf_counts[1] + 1):
            for right in range(leaf_counts[2] + 1):
                choices = (left, middle, right)
                counts = tuple(
                    plus_counts[index] + choices[index]
                    for index in range(3)
                )
                weight = Fraction(
                    comb(leaf_counts[0], left)
                    * comb(leaf_counts[1], middle)
                    * comb(leaf_counts[2], right),
                    denominator,
                )
                centered_sum = sum(
                    2 * choices[index] - leaf_counts[index]
                    for index in range(3)
                )
                area, slack = raw_pure_plus_quantities(counts)
                total += weight * (slack + centered_sum * area)
    return total


def pure_plus_sbp_atom(
    counts: tuple[int, int, int], selections: tuple[int, int, int]
) -> Fraction:
    """Boolean summation-by-parts atom for the plus/leaf sector."""

    area, slack = raw_pure_plus_quantities(counts)
    total = slack
    for index, selected in enumerate(selections):
        if not selected:
            continue
        assert counts[index] >= 1
        previous = list(counts)
        previous[index] -= 1
        previous_area, _ = raw_pure_plus_quantities(tuple(previous))
        total += selected * (area - previous_area)
    return total


def plus_leaf_sbp_slack(
    plus_counts: tuple[int, int, int],
    leaf_counts: tuple[int, int, int],
) -> Fraction:
    """Evaluate the Boolean summation-by-parts form of the slack."""

    total = Fraction(0)
    denominator = 2 ** sum(leaf_counts)
    for left in range(leaf_counts[0] + 1):
        for middle in range(leaf_counts[1] + 1):
            for right in range(leaf_counts[2] + 1):
                selections = (left, middle, right)
                counts = tuple(
                    plus_counts[index] + selections[index]
                    for index in range(3)
                )
                weight = Fraction(
                    comb(leaf_counts[0], left)
                    * comb(leaf_counts[1], middle)
                    * comb(leaf_counts[2], right),
                    denominator,
                )
                total += weight * pure_plus_sbp_atom(counts, selections)
    return total


def verify_plus_leaf_family(max_total: int = 15) -> dict[str, object]:
    """Verify the plus/leaf reduction and bounded exhaustive positivity."""

    # Locally, y=1+x gives
    #   y^c ((1+y)/2)^d = E[y^(c+J)],
    #   N = E[(2(c+J)+(2J-d)) y^(c+J)],  J~Bin(d,1/2).
    # Equality of (p,g,n) proves the identity for every trilinear context.
    local_checked = 0
    pure_state_cache: dict[int, tuple[Fraction, Vector3, Vector3]] = {}
    for total in range(max_total + 1):
        for plus_count in range(total + 1):
            leaf_count = total - plus_count
            predicted_p = Fraction(0)
            predicted_g = [Fraction(0)] * 3
            predicted_n = [Fraction(0)] * 3
            for choice in range(leaf_count + 1):
                pure_count = plus_count + choice
                if pure_count not in pure_state_cache:
                    pure_state_cache[pure_count] = bag_state((0, 0, pure_count, 0))
                pure_p, pure_g, _ = pure_state_cache[pure_count]
                weight = Fraction(comb(leaf_count, choice), 2**leaf_count)
                coefficient = 2 * pure_count + 2 * choice - leaf_count
                predicted_p += weight * pure_p
                for order in range(3):
                    predicted_g[order] += weight * pure_g[order]
                    predicted_n[order] += weight * coefficient * pure_g[order]
            direct = bag_state((0, 0, plus_count, leaf_count))
            assert direct == (predicted_p, tuple(predicted_g), tuple(predicted_n))
            local_checked += 1

    # Directly check the resulting global trilinear identity on a nontrivial
    # finite grid as an independent guard against a transcription error.
    global_checked = 0
    for total in range(8):
        for composition in weak_compositions(total, 6):
            bags = (
                (composition[0], composition[1]),
                (composition[2], composition[3]),
                (composition[4], composition[5]),
            )
            if not (bags[0] <= bags[1] <= bags[2]):
                continue
            direct = boundary_slack(
                tuple(bag_state((0, 0, counts[0], counts[1])) for counts in bags)
            )
            reduced = plus_leaf_binomial_slack(
                tuple(counts[0] for counts in bags),
                tuple(counts[1] for counts in bags),
            )
            assert direct == reduced
            global_checked += 1

    sbp_checked = 0
    for total in range(8):
        for composition in weak_compositions(total, 6):
            plus_counts = (
                composition[0], composition[2], composition[4]
            )
            leaf_counts = (
                composition[1], composition[3], composition[5]
            )
            assert plus_leaf_sbp_slack(
                plus_counts, leaf_counts
            ) == plus_leaf_binomial_slack(plus_counts, leaf_counts)
            sbp_checked += 1
    assert sbp_checked == 1716

    assert pure_plus_sbp_atom((1, 1, 1), (1, 1, 1)) == Fraction(-9, 128)
    assert pure_plus_sbp_atom((2, 1, 1), (2, 1, 1)) == Fraction(9, 128)
    assert pure_plus_sbp_atom((1, 0, 0), (1, 0, 0)) == Fraction(3, 8)

    expected_values = (
        Fraction(0),
        Fraction(3, 16),
        Fraction(69, 256),
        Fraction(15, 64),
        Fraction(71, 256),
        Fraction(625, 2048),
        Fraction(1287, 4096),
        Fraction(1455, 4096),
        Fraction(1633, 4096),
        Fraction(29307, 65536),
        Fraction(272259, 524288),
        Fraction(2531079, 4194304),
        Fraction(1420659, 2097152),
        Fraction(25829109, 33554432),
        Fraction(940088061, 1073741824),
        Fraction(8555882985, 8589934592),
    )
    expected_configurations = (
        ((0, 0), (0, 0), (0, 0)),
        ((0, 0), (0, 0), (0, 1)),
        ((0, 0), (0, 1), (0, 1)),
        ((1, 0), (1, 0), (1, 0)),
        ((1, 0), (1, 0), (1, 1)),
        ((1, 0), (1, 1), (1, 1)),
        ((1, 1), (1, 1), (1, 1)),
        ((1, 2), (2, 0), (2, 0)),
        ((1, 2), (1, 2), (2, 0)),
        ((1, 2), (1, 2), (1, 2)),
        ((0, 4), (1, 2), (1, 2)),
        ((0, 4), (0, 4), (1, 2)),
        ((1, 3), (1, 3), (1, 3)),
        ((0, 5), (1, 3), (1, 3)),
        ((0, 5), (0, 5), (1, 3)),
        ((0, 5), (0, 5), (0, 5)),
    )

    state_cache: dict[tuple[int, int], tuple[Fraction, Vector3, Vector3]] = {}
    rows: list[dict[str, object]] = []
    exhaustive_checked = 0
    for total in range(max_total + 1):
        minimum: Fraction | None = None
        minimizer: tuple[tuple[int, int], ...] | None = None
        for composition in weak_compositions(total, 6):
            bags = (
                (composition[0], composition[1]),
                (composition[2], composition[3]),
                (composition[4], composition[5]),
            )
            if not (bags[0] <= bags[1] <= bags[2]):
                continue
            states = []
            for counts in bags:
                if counts not in state_cache:
                    state_cache[counts] = bag_state((0, 0, counts[0], counts[1]))
                states.append(state_cache[counts])
            value = boundary_slack(tuple(states))
            exhaustive_checked += 1
            if minimum is None or value < minimum:
                minimum = value
                minimizer = bags
        assert minimum == expected_values[total]
        assert minimizer == expected_configurations[total]
        assert minimum == 0 if total == 0 else minimum > 0
        rows.append(
            {
                "total_components": total,
                "minimum_slack": fraction_text(minimum),
                "canonical_minimizer": [list(counts) for counts in minimizer],
            }
        )

    return {
        "status": "PASS",
        "types": ["plus", "leaf"],
        "binomial_state_identity": (
            "P=E[y^(c+J)], N=E[(2(c+J)+2J-d)y^(c+J)], J~Bin(d,1/2)"
        ),
        "local_bags_checked": local_checked,
        "maximum_local_bag_size": max_total,
        "global_identity_maximum_total": 7,
        "global_identity_configurations_checked": global_checked,
        "boolean_sbp_compositions_checked": sbp_checked,
        "exceptional_atom": "T((1,1,1),(1,1,1))=-9/128",
        "amortizing_atoms": [
            "T((2,1,1),(2,1,1))=9/128",
            "T((1,0,0),(1,0,0))=3/8",
        ],
        "exhaustive_maximum_total": max_total,
        "exhaustive_canonical_configurations_checked": exhaustive_checked,
        "minima": rows,
    }


def verify_plus_leaf_atom_cone() -> dict[str, object]:
    """Audit the exact positive-coefficient certificates for the SBP atoms."""

    zero = (0, 0, 0)
    one: MultiPoly = {zero: Fraction(1)}
    variables: list[MultiPoly] = []
    for index in range(3):
        exponent = [0, 0, 0]
        exponent[index] = 1
        variables.append({tuple(exponent): Fraction(1)})

    def constant(value: int) -> MultiPoly:
        return {} if value == 0 else {zero: Fraction(value)}

    def add_many(*polys: MultiPoly) -> MultiPoly:
        out: MultiPoly = {}
        for poly in polys:
            out = multi_add(out, poly)
        return out

    def multiply_many(*polys: MultiPoly) -> MultiPoly:
        out = one
        for poly in polys:
            out = multi_multiply(out, poly)
        return out

    def linear(
        constant_term: int, x: int = 0, y: int = 0, z: int = 0
    ) -> MultiPoly:
        return add_many(
            constant(constant_term),
            multi_scale(variables[0], x),
            multi_scale(variables[1], y),
            multi_scale(variables[2], z),
        )

    a_value, b_value, c_value = variables
    symmetric_sum = add_many(a_value, b_value, c_value)
    pair_sum = add_many(
        multi_multiply(a_value, b_value),
        multi_multiply(a_value, c_value),
        multi_multiply(b_value, c_value),
    )
    triple_product = multiply_many(a_value, b_value, c_value)
    p_plus = add_many(
        multi_multiply(multi_power(symmetric_sum, 2), pair_sum),
        multi_power(pair_sum, 2),
        multi_scale(multi_multiply(symmetric_sum, triple_product), -10),
        multi_power(symmetric_sum, 3),
        multi_scale(multi_multiply(symmetric_sum, pair_sum), 4),
        multi_scale(triple_product, -36),
        multi_scale(
            multi_add(multi_power(symmetric_sum, 2), pair_sum, Fraction(-1)),
            5,
        ),
        multi_scale(symmetric_sum, 3),
    )
    q_plus = add_many(
        multi_scale(multi_multiply(symmetric_sum, pair_sum), 5),
        multi_scale(triple_product, -33),
        multi_scale(multi_power(symmetric_sum, 2), 5),
        pair_sum,
        multi_scale(symmetric_sum, 13),
        constant(9),
    )

    denominators: list[MultiPoly] = []
    differences: list[MultiPoly] = []
    for index in range(3):
        denominator = add_many(multi_scale(variables[index], 2), constant(-1))
        denominators.append(denominator)
        images = list(variables)
        images[index] = add_many(variables[index], constant(-1))
        previous_q = multi_substitute(q_plus, tuple(images))
        differences.append(
            multi_add(
                multi_multiply(denominator, q_plus),
                multi_multiply(
                    add_many(variables[index], constant(3)), previous_q
                ),
                Fraction(-1),
            )
        )

    def numerator(mask: int) -> MultiPoly:
        selected = [index for index in range(3) if mask & (1 << index)]
        out = multi_scale(
            multiply_many(p_plus, *(denominators[index] for index in selected)),
            5,
        )
        for index in selected:
            out = multi_add(
                out,
                multiply_many(
                    variables[index],
                    differences[index],
                    *(
                        denominators[other]
                        for other in selected
                        if other != index
                    ),
                ),
            )
        return out

    def metadata(poly: MultiPoly) -> tuple[int, int, int, int, int]:
        values = list(poly.values())
        assert values and all(value.denominator == 1 for value in values)
        return (
            len(values),
            int(min(values)),
            int(max(values)),
            int(poly.get(zero, Fraction(0))),
            int(sum(values, Fraction(0))),
        )

    certificates = (
        (
            numerator(1),
            (
                (linear(1, 1), linear(1, 1, 1), linear(1, 1, 1, 1)),
                (linear(1, 1, 1), linear(0, 1), linear(1, 1, 1, 1)),
                (linear(1, 1, 1, 1), linear(0, 1), linear(0, 1, 1)),
            ),
            (
                (48, 5, 2324, 204, 23325),
                (52, 10, 3510, 168, 40560),
                (55, 15, 2604, 36, 38675),
            ),
        ),
        (
            numerator(3),
            (
                (linear(1, 1, 1), linear(1, 1, 1, 1), linear(0, 1)),
                (linear(1, 1), linear(2, 1, 1, 1), linear(1, 1, 1)),
                (linear(1, 1), linear(1, 1, 1), linear(1, 1, 1, 1)),
            ),
            (
                (80, 30, 17484, 126, 315840),
                (75, 15, 26897, 1500, 372270),
                (70, 10, 10382, 48, 119550),
            ),
        ),
        (
            numerator(7),
            (
                (linear(2, 1), linear(2, 1, 1), linear(2, 1, 1, 1)),
                (linear(1), linear(2, 1), linear(2, 1, 1)),
            ),
            (
                (105, 60, 537024, 47250, 7602840),
                (25, 30, 32238, 7200, 235620),
            ),
        ),
    )

    metadata_rows: list[list[int]] = []
    for source, maps, expected_rows in certificates:
        for images, expected in zip(maps, expected_rows):
            transformed = multi_substitute(source, images)
            assert transformed and all(value > 0 for value in transformed.values())
            observed = metadata(transformed)
            assert observed == expected
            metadata_rows.append(list(observed))

    full_corner = numerator(7)
    one_one_tail = multi_substitute(
        full_corner,
        (linear(1), linear(1), linear(2, 0, 0, 1)),
    )
    assert one_one_tail == {
        (0, 0, 0): Fraction(540),
        (0, 0, 1): Fraction(1617),
        (0, 0, 2): Fraction(1386),
        (0, 0, 3): Fraction(462),
        (0, 0, 4): Fraction(45),
    }
    assert multi_substitute(
        full_corner, (linear(1), linear(1), linear(1))
    ) == {zero: Fraction(-108)}

    amortization_checks = 0
    for left in range(1, 9):
        for middle in range(1, 9):
            for right in range(1, 9):
                leaf_counts = (left, middle, right)
                total_leaves = sum(leaf_counts)
                negative_count = left * middle * right
                two_count = sum(
                    comb(leaf_counts[index], 2)
                    * leaf_counts[(index + 1) % 3]
                    * leaf_counts[(index + 2) % 3]
                    for index in range(3)
                )
                assert 2 * two_count == negative_count * (total_leaves - 3)
                if total_leaves >= 5:
                    assert two_count >= negative_count
                else:
                    assert 9 * (two_count - negative_count) + 48 * total_leaves > 0
                amortization_checks += 1

    return {
        "status": "PASS",
        "box_corner_masks": [0, 1, 2, 3, 4, 5, 6, 7],
        "positive_coefficient_certificate_metadata": metadata_rows,
        "full_corner_tail_polynomial": "45z^4+462z^3+1386z^2+1617z+540",
        "unique_negative_corner": "N_full(1,1,1)=-108",
        "unique_negative_atom": "T((1,1,1),(1,1,1))=-9/128",
        "amortization_count_checks": amortization_checks,
    }


def verify_diagonal_plus_minus_family(max_count: int = 20) -> dict[str, object]:
    """Audit the closed slack identity for three identical +/- bags."""

    checked = 0
    for minus_count in range(max_count + 1):
        for plus_count in range(max_count + 1):
            state = bag_state((minus_count, 0, plus_count, 0))
            g_zero = state[1][0]
            normalized_state = (
                state[0] / g_zero,
                tuple(value / g_zero for value in state[1]),
                tuple(value / g_zero for value in state[2]),
            )
            direct = boundary_slack(
                (normalized_state, normalized_state, normalized_state)
            )
            a = Fraction(minus_count)
            c = Fraction(plus_count)
            positive_factor = (
                20 * a * a * c
                + 9 * a * a
                + 8 * a * c * c
                + 36 * a * c
                + 12 * a
                + 15 * c * c
                + 15 * c
            )
            expected = (
                3 * (2 * a + 3) * (2 * c + 1) * positive_factor
                / ((a + c + 2) ** 3 * (a + c + 3) ** 2)
            )
            assert direct == expected
            assert expected == 0 if minus_count == plus_count == 0 else expected > 0
            checked += 1

    return {
        "status": "PASS",
        "normalization": "divide each bag state by its g_0 coordinate",
        "exact_grid": f"0..{max_count} for both minus and plus multiplicities",
        "pairs_checked": checked,
        "identity": (
            "S=3(2a+3)(2c+1)(20a^2c+9a^2+8ac^2+36ac+12a+15c^2+15c)"
            "/((a+c+2)^3(a+c+3)^2)"
        ),
        "equality": "a=c=0 only",
    }


def verify_arbitrary_plus_minus_jacobi_subcone() -> dict[str, object]:
    """Audit the polynomial identity and finite residue in the +/- proof."""

    zero = (0, 0, 0)
    one: MultiPoly = {zero: Fraction(1)}
    variables: list[MultiPoly] = []
    for index in range(3):
        exponent = [0, 0, 0]
        exponent[index] = 1
        variables.append({tuple(exponent): Fraction(1)})

    def derivative(poly: MultiPoly, index: int) -> MultiPoly:
        out: MultiPoly = {}
        for exponent, coefficient in poly.items():
            if exponent[index] == 0:
                continue
            reduced = list(exponent)
            reduced[index] -= 1
            out[tuple(reduced)] = coefficient * exponent[index]
        return out

    edge_product = one
    for left, right in ((0, 1), (1, 2), (2, 0)):
        pair = multi_multiply(variables[left], variables[right])
        edge_product = multi_multiply(
            edge_product, multi_add(one, pair, Fraction(-1))
        )
    square_product = one
    for variable in variables:
        square_product = multi_multiply(
            square_product,
            multi_add(one, multi_multiply(variable, variable), Fraction(-1)),
        )
    wedge = multi_add(edge_product, square_product, Fraction(-1))

    wedge_squares: MultiPoly = {}
    gamma: MultiPoly = {}
    for left, right, third in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        difference = multi_add(variables[left], variables[right], Fraction(-1))
        difference_squared = multi_multiply(difference, difference)
        one_minus_square = multi_add(
            one,
            multi_multiply(variables[third], variables[third]),
            Fraction(-1),
        )
        wedge_squares = multi_add(
            wedge_squares,
            multi_multiply(difference_squared, one_minus_square),
            Fraction(1, 2),
        )
        one_plus_third = multi_add(one, variables[third])
        gamma = multi_add(
            gamma,
            multi_multiply(difference_squared, one_plus_third),
        )
    assert wedge == wedge_squares

    stein_sum: MultiPoly = {}
    for index in range(3):
        stein_sum = multi_add(
            stein_sum,
            multi_multiply(
                multi_add(one, variables[index]), derivative(wedge, index)
            ),
        )
    assert multi_add(
        multi_add({}, wedge, Fraction(4)), stein_sum, Fraction(-1)
    ) == gamma

    expected_minima = (
        Fraction(1, 2),
        Fraction(21, 16),
        Fraction(29, 12),
        Fraction(23, 8),
        Fraction(145, 48),
    )
    residue_checked = 0
    residue_rows: list[dict[str, object]] = []
    for total_components, expected_minimum in enumerate(expected_minima, 1):
        minimum: Fraction | None = None
        minimizer: tuple[tuple[int, int], ...] | None = None
        for composition in weak_compositions(total_components, 6):
            bags = (
                (composition[0], composition[1]),
                (composition[2], composition[3]),
                (composition[4], composition[5]),
            )
            if sum(bag[0] for bag in bags) != 1:
                continue
            if not (bags[0] <= bags[1] <= bags[2]):
                continue
            normalized_states = []
            for minus_count, plus_count in bags:
                state = bag_state((minus_count, 0, plus_count, 0))
                g_zero = state[1][0]
                normalized_states.append(
                    (
                        state[0] / g_zero,
                        tuple(value / g_zero for value in state[1]),
                        tuple(value / g_zero for value in state[2]),
                    )
                )
            value = boundary_slack(tuple(normalized_states))
            residue_checked += 1
            if minimum is None or value < minimum:
                minimum = value
                minimizer = bags
        assert minimum == expected_minimum
        assert minimizer is not None
        residue_rows.append(
            {
                "total_components": total_components,
                "minimum_normalized_slack": fraction_text(minimum),
                "canonical_minimizer": [list(bag) for bag in minimizer],
            }
        )
    assert residue_checked == 22

    # With M=sum(minus), K=sum(plus), the strict analytic tail is
    # 4M+K>=9. Besides the preceding M=1, K=0..4 cases, its entire
    # M>0 complement contains just these two M=2, K=0 orbits.
    pure_minus_residue = []
    for counts, expected in (
        ((0, 0, 2), Fraction(1)),
        ((0, 1, 1), Fraction(35, 48)),
    ):
        states = tuple(bag_state((a, 0, 0, 0)) for a in counts)
        mass = states[0][1][0] * states[1][1][0] * states[2][1][0]
        value = boundary_slack(states) / mass
        assert value == expected and value > 0
        pure_minus_residue.append({"minus": counts, "slack": str(value)})

    return {
        "status": "PASS",
        "wedge_identity": (
            "W=sum_cyclic((x-y)^2*(1-z^2))/2"
        ),
        "jacobi_stein_identity": (
            "4W-sum_i(1+x_i)*partial_i(W)="
            "sum_cyclic((x-y)^2*(1+z))"
        ),
        "finite_residue": "M=1,K=0..4 and M=2,K=0; K counts plus components",
        "finite_residue_configurations_checked": residue_checked,
        "finite_residue_minima": residue_rows,
        "two_minus_zero_plus_residue": pure_minus_residue,
        "total_empty_mask_residue_checked": residue_checked + len(pure_minus_residue),
        "large_parameter_condition": "4*M+K>=9",
    }


def verify_endpoint_redundancy() -> dict[str, object]:
    minus_h, minus_e = ENDPOINT_TYPES[0]
    one_third_h, one_third_e = ENDPOINT_TYPES[1]
    leaf_h, leaf_e = ENDPOINT_TYPES[3]
    interpolated_h = poly_add(
        poly_scale(minus_h, Fraction(1, 9)),
        poly_scale(leaf_h, Fraction(8, 9)),
    )
    interpolated_e = poly_add(
        poly_scale(minus_e, Fraction(1, 9)),
        poly_scale(leaf_e, Fraction(8, 9)),
    )
    assert one_third_h == interpolated_h
    assert one_third_e == interpolated_e
    return {
        "status": "PASS",
        "identity": "(h_one_third,e_one_third)=(h_minus,e_minus)/9+8(h_leaf,e_leaf)/9",
        "consequence": (
            "separate affinity in every component removes the one_third endpoint; "
            "three triangle bags require only the nine (-,+,leaf) multiplicities"
        ),
    }


def determinant_3(matrix: tuple[tuple[Fraction, ...], ...]) -> Fraction:
    result = Fraction(0)
    for order in permutations(range(3)):
        inversions = sum(
            order[left] > order[right]
            for left in range(3)
            for right in range(left + 1, 3)
        )
        term = Fraction(-1 if inversions % 2 else 1)
        for row in range(3):
            term *= matrix[row][order[row]]
        result += term
    return result


def verify_obstructions() -> dict[str, object]:
    leaf_moments = (Fraction(3, 16), Fraction(7, 64), Fraction(-5, 32))
    toeplitz = (
        (leaf_moments[0], leaf_moments[1], leaf_moments[2]),
        (leaf_moments[1], leaf_moments[0], leaf_moments[1]),
        (leaf_moments[2], leaf_moments[1], leaf_moments[0]),
    )
    toeplitz_determinant = determinant_3(toeplitz)
    assert toeplitz_determinant == Fraction(-407, 65536)

    empty = bag_state((0, 0, 0, 0))
    plus = bag_state((0, 0, 1, 0))
    leaf = bag_state((0, 0, 0, 1))
    before = boundary_slack((empty, empty, plus))
    after = boundary_slack((leaf, empty, plus))
    assert before == Fraction(15, 32)
    assert after == Fraction(29, 64)
    assert after - before == Fraction(-1, 64)

    return {
        "status": "PASS",
        "local_toeplitz_psd_failure": {
            "one_leaf_post_stein_moments": [fraction_text(value) for value in leaf_moments],
            "determinant": fraction_text(toeplitz_determinant),
        },
        "scalar_insertion_monotonicity_failure": {
            "before_configuration": [
                [0, 0, 0, 0],
                [0, 0, 0, 0],
                [0, 0, 1, 0],
            ],
            "after_configuration": [
                [0, 0, 0, 1],
                [0, 0, 0, 0],
                [0, 0, 1, 0],
            ],
            "before_slack": fraction_text(before),
            "after_slack": fraction_text(after),
            "change": fraction_text(after - before),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("triangle_three_vertex_boundary_verification.json"),
    )
    args = parser.parse_args()

    report = {
        "verifier": "verify_triangle_boundary.py",
        "arithmetic": "exact fractions.Fraction",
        "trilinear_reduction": verify_trilinear_reduction(),
        "corner_enumeration": verify_corner_enumeration(),
        "pure_endpoint_families": verify_pure_families(),
        "plus_leaf_family": verify_plus_leaf_family(),
        "plus_leaf_atom_cone": verify_plus_leaf_atom_cone(),
        "diagonal_plus_minus_family": verify_diagonal_plus_minus_family(),
        "arbitrary_plus_minus_jacobi_subcone": (
            verify_arbitrary_plus_minus_jacobi_subcone()
        ),
        "endpoint_redundancy": verify_endpoint_redundancy(),
        "obstructions": verify_obstructions(),
        "overall_status": "PASS",
    }
    args.output.write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
