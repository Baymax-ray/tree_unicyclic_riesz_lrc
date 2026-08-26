#!/usr/bin/env python3
"""Exact audits for the all-unicyclic linear theorem and local triangle theorem.

This is an independent finite verifier for the algebraic identities used in
the accompanying manuscript.  The all-size conclusions still rest on the
symbolic proofs in that note.  Every polynomial and moment computation here
uses fractions.Fraction; the only irrationality is represented in the exact
quadratic field Q(sqrt(2)).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Iterable

import networkx as nx


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from tree_message_core import evaluate_at_half  # noqa: E402
from verify_unicyclic_transfer import flow_polynomial  # noqa: E402


Poly = tuple[Fraction, ...]
Matrix = list[list[Fraction]]


def fraction_text(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def trim(values: Iterable[Fraction]) -> Poly:
    out = list(values)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out) if out else (Fraction(0),)


def poly_add(left: Poly, right: Poly) -> Poly:
    out = [Fraction(0)] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] += value
    for index, value in enumerate(right):
        out[index] += value
    return trim(out)


def poly_sub(left: Poly, right: Poly) -> Poly:
    return poly_add(left, poly_scale(right, Fraction(-1)))


def poly_scale(poly: Poly, scalar: Fraction | int) -> Poly:
    scalar = Fraction(scalar)
    return trim(scalar * value for value in poly)


def poly_mul(left: Poly, right: Poly) -> Poly:
    out = [Fraction(0)] * (len(left) + len(right) - 1)
    for left_degree, left_value in enumerate(left):
        for right_degree, right_value in enumerate(right):
            out[left_degree + right_degree] += left_value * right_value
    return trim(out)


def poly_pow(poly: Poly, exponent: int) -> Poly:
    out: Poly = (Fraction(1),)
    for _ in range(exponent):
        out = poly_mul(out, poly)
    return out


def arcsine_moment(degree: int) -> Fraction:
    if degree % 2:
        return Fraction(0)
    half = degree // 2
    return Fraction(math.comb(2 * half, half), 4**half)


def integrate(poly: Poly) -> Fraction:
    return sum(
        (
            coefficient * arcsine_moment(degree)
            for degree, coefficient in enumerate(poly)
        ),
        Fraction(0),
    )


CHEBYSHEV: tuple[Poly, ...] = (
    (Fraction(1),),
    (Fraction(0), Fraction(1)),
    (Fraction(-1), Fraction(0), Fraction(2)),
)


def fourier_moment(poly: Poly, frequency: int) -> Fraction:
    return integrate(poly_mul(poly, CHEBYSHEV[frequency]))


def toeplitz_three(poly: Poly) -> Matrix:
    moments = [fourier_moment(poly, frequency) for frequency in range(3)]
    return [
        [moments[abs(row - column)] for column in range(3)]
        for row in range(3)
    ]


def matrix_scale(matrix: Matrix, scalar: Fraction) -> Matrix:
    return [[scalar * value for value in row] for row in matrix]


def determinant_two(matrix: Matrix) -> Fraction:
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def determinant_three(matrix: Matrix) -> Fraction:
    return (
        matrix[0][0]
        * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1]
        * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2]
        * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
    )


def matrix_multiply(left: Matrix, right: Matrix) -> Matrix:
    return [
        [
            sum(
                (
                    left[row][middle] * right[middle][column]
                    for middle in range(len(right))
                ),
                Fraction(0),
            )
            for column in range(len(right[0]))
        ]
        for row in range(len(left))
    ]


def matrix_trace(matrix: Matrix) -> Fraction:
    return sum(
        (matrix[index][index] for index in range(len(matrix))), Fraction(0)
    )


def identity_matrix(size: int) -> Matrix:
    return [
        [Fraction(row == column) for column in range(size)]
        for row in range(size)
    ]


@dataclass(frozen=True)
class SqrtTwo:
    """An exact element p + q sqrt(2)."""

    rational: Fraction = Fraction(0)
    radical: Fraction = Fraction(0)

    def __add__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        other = as_surd(other)
        return SqrtTwo(
            self.rational + other.rational, self.radical + other.radical
        )

    def __radd__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        return self + other

    def __neg__(self) -> SqrtTwo:
        return SqrtTwo(-self.rational, -self.radical)

    def __sub__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        return self + (-as_surd(other))

    def __rsub__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        return as_surd(other) - self

    def __mul__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        other = as_surd(other)
        return SqrtTwo(
            self.rational * other.rational
            + 2 * self.radical * other.radical,
            self.rational * other.radical
            + self.radical * other.rational,
        )

    def __rmul__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        return self * other

    def __pow__(self, exponent: int) -> SqrtTwo:
        assert exponent >= 0
        out = SqrtTwo(Fraction(1), Fraction(0))
        for _ in range(exponent):
            out = out * self
        return out

    def reciprocal(self) -> SqrtTwo:
        norm = self.rational**2 - 2 * self.radical**2
        assert norm != 0
        return SqrtTwo(self.rational / norm, -self.radical / norm)

    def __truediv__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        return self * as_surd(other).reciprocal()

    def __rtruediv__(self, other: SqrtTwo | Fraction | int) -> SqrtTwo:
        return as_surd(other) * self.reciprocal()

    def sign(self) -> int:
        p = self.rational
        q = self.radical
        if q == 0:
            return (p > 0) - (p < 0)
        if p >= 0 and q > 0:
            return 1
        if p <= 0 and q < 0:
            return -1
        comparison = p * p - 2 * q * q
        if comparison == 0:
            return 0
        if p > 0:
            return 1 if comparison > 0 else -1
        return 1 if comparison < 0 else -1

    def text(self) -> str:
        return f"({fraction_text(self.rational)})+({fraction_text(self.radical)})*sqrt(2)"


def as_surd(value: SqrtTwo | Fraction | int) -> SqrtTwo:
    if isinstance(value, SqrtTwo):
        return value
    return SqrtTwo(Fraction(value), Fraction(0))


def audit_transfer_split(max_length: int) -> dict[str, int]:
    states = [
        (Fraction(5, 4), Fraction(-1, 7), Fraction(2, 9)),
        (Fraction(7, 6), Fraction(1, 5), Fraction(-3, 11)),
        (Fraction(9, 8), Fraction(-2, 13), Fraction(1, 4)),
    ]
    checked = 0
    for length in range(1, max_length + 1):
        full_product = identity_matrix(3)
        even_product = identity_matrix(2)
        odd_product = Fraction(1)
        for index in range(length):
            p, q, r = states[index % len(states)]
            full = [
                [-p / 2, q, -r / 2],
                [-q / 2, p, -q / 2],
                [-r / 2, q, -p / 2],
            ]
            even = [[-(p + r) / 2, q], [-q, p]]
            odd = (r - p) / 2
            full_product = matrix_multiply(full_product, full)
            even_product = matrix_multiply(even_product, even)
            odd_product *= odd
        assert matrix_trace(full_product) == matrix_trace(even_product) + odd_product
        checked += 1
    return {"lengths_checked": checked}


def audit_bag_cone(max_endpoint_count: int) -> dict[str, int | str]:
    pairs = 0
    smallest_first: Fraction | None = None
    smallest_second: Fraction | None = None
    smallest_third: Fraction | None = None
    for a in range(max_endpoint_count + 1):
        for b in range(max_endpoint_count + 1):
            k = a + b
            p_poly = poly_mul(
                poly_pow((Fraction(1), Fraction(1)), a),
                poly_pow((Fraction(1), Fraction(-1)), b),
            )
            coefficient_a = Fraction(11 * a - b + 17, 6)
            coefficient_b = Fraction(11 * a + 11 * b + 23, 6)
            q_poly = poly_mul(
                p_poly, (coefficient_a, -coefficient_b)
            )
            i_zero = integrate(p_poly)
            normalized = matrix_scale(toeplitz_three(q_poly), 1 / i_zero)
            first = normalized[0][0]
            second = determinant_two(normalized)
            third = determinant_three(normalized)

            expected_first = Fraction(
                (2 * b + 1) * (5 * a + 5 * b + 17),
                6 * (k + 1),
            )
            expected_second = Fraction(
                (2 * a + 1)
                * (2 * b + 1) ** 2
                * (
                    27 * a
                    + 49 * b
                    + 10 * a * b
                    + 10 * b * b
                    + 57
                )
                * (5 * a + 5 * b + 11),
                36 * (k + 1) ** 2 * (k + 2) ** 2,
            )
            expected_third = Fraction(
                (2 * a + 1) ** 2
                * (2 * b + 1) ** 3
                * (
                    27 * a
                    + 37 * b
                    + 10 * a * b
                    + 10 * b * b
                    + 51
                )
                * (
                    50 * a * a * b
                    + 3 * a * a
                    + 100 * a * b * b
                    + 298 * a * b
                    + 78 * a
                    + 50 * b**3
                    + 295 * b * b
                    + 464 * b
                    + 147
                ),
                54 * (k + 1) ** 3 * (k + 2) ** 3 * (k + 3) ** 2,
            )
            assert first == expected_first
            assert second == expected_second
            assert third == expected_third
            assert first > 0 and second > 0 and third > 0
            smallest_first = first if smallest_first is None else min(smallest_first, first)
            smallest_second = (
                second if smallest_second is None else min(smallest_second, second)
            )
            smallest_third = third if smallest_third is None else min(smallest_third, third)
            pairs += 1
    assert smallest_first is not None
    assert smallest_second is not None
    assert smallest_third is not None
    return {
        "endpoint_pairs_checked": pairs,
        "smallest_first_minor": fraction_text(smallest_first),
        "smallest_second_minor": fraction_text(smallest_second),
        "smallest_third_minor": fraction_text(smallest_third),
    }


def audit_additive_bag_cone(
    max_endpoint_count: int,
) -> dict[str, int | str]:
    """Reconstruct the sharpened bag minors in Q(sqrt(2))."""

    q_value = SqrtTwo(Fraction(0), Fraction(1))
    pairs = 0
    bag_size_component_identities = 0
    singular_pairs: list[tuple[int, int]] = []
    for a in range(max_endpoint_count + 1):
        for b in range(max_endpoint_count + 1):
            k = a + b
            n_value = k + 1
            p_poly = poly_mul(
                poly_pow((Fraction(1), Fraction(1)), a),
                poly_pow((Fraction(1), Fraction(-1)), b),
            )
            i_zero = integrate(p_poly)
            raw_moments = [
                integrate((Fraction(0),) * degree + p_poly) / i_zero
                for degree in range(4)
            ]
            gamma = (
                Fraction(1),
                raw_moments[1],
                2 * raw_moments[2] - 1,
            )
            xi = (
                raw_moments[1],
                raw_moments[2],
                2 * raw_moments[3] - raw_moments[1],
            )
            coefficient_a = SqrtTwo(
                Fraction(11 * a - b, 6) + 1, Fraction(1)
            )
            coefficient_b = SqrtTwo(
                Fraction(11 * k, 6) + 2, Fraction(1)
            )
            for excess in range(max_endpoint_count + 1):
                bag_size = k + 1 + excess
                component_mass = bag_size - 1
                refined_coefficient = SqrtTwo(
                    Fraction(bag_size) + Fraction(11 * (k + 1), 6)
                    - Fraction(11, 6),
                    Fraction(1),
                )
                assert (
                    refined_coefficient - component_mass - k
                    == SqrtTwo(Fraction(1) + Fraction(5 * k, 6), Fraction(1))
                )
                bag_size_component_identities += 1
            kappa = [
                coefficient_a * gamma[index]
                - coefficient_b * xi[index]
                for index in range(3)
            ]
            first = kappa[0]
            second = kappa[0] * kappa[0] - kappa[1] * kappa[1]
            third = (
                kappa[0] ** 3
                - 2 * kappa[0] * kappa[1] * kappa[1]
                + 2 * kappa[1] * kappa[1] * kappa[2]
                - kappa[0] * kappa[2] * kappa[2]
            )

            expected_first = (
                Fraction((2 * b + 1), 6 * n_value)
                * SqrtTwo(Fraction(5 * a + 5 * b + 6), Fraction(6))
            )
            first_d2_factor = SqrtTwo(Fraction(k), Fraction(6, 5))
            second_d2_factor = SqrtTwo(
                Fraction(
                    50 * a * b
                    + 50 * b * b
                    + 135 * a
                    + 135 * b
                    + 120
                ),
                Fraction(60 * b + 90),
            )
            expected_second = (
                Fraction(
                    (2 * a + 1) * (2 * b + 1) ** 2,
                    36 * n_value**2 * (n_value + 1) ** 2,
                )
                * first_d2_factor
                * second_d2_factor
            )
            first_d3_factor = SqrtTwo(
                Fraction(
                    500 * a * b
                    + 500 * b * b
                    + 1350 * a
                    + 750 * b
                    + 900
                ),
                Fraction(600 * b + 900),
            )
            second_d3_factor = SqrtTwo(
                Fraction(
                    a * a * b
                    + 2 * a * b * b
                    + b**3
                )
                + Fraction(3 * a * a, 50)
                + Fraction(39 * a * b, 25)
                - Fraction(126 * a, 25)
                + Fraction(3 * b * b, 2)
                + Fraction(18 * b, 25),
                Fraction(
                    12 * a * b
                    + 18 * a
                    + 12 * b * b
                    + 18 * b,
                    5,
                ),
            )
            expected_third = (
                Fraction(
                    (2 * a + 1) ** 2 * (2 * b + 1) ** 3,
                    54
                    * n_value**3
                    * (n_value + 1) ** 3
                    * (n_value + 2) ** 2,
                )
                * first_d3_factor
                * second_d3_factor
            )
            assert first == expected_first
            assert second == expected_second
            assert third == expected_third
            assert first.sign() > 0
            assert second.sign() > 0
            assert third.sign() >= 0
            if third.sign() == 0:
                singular_pairs.append((a, b))
            pairs += 1
    assert singular_pairs == [(0, 0)]
    assert (SqrtTwo(Fraction(0), Fraction(5)) - 7).sign() > 0
    return {
        "endpoint_pairs_checked": pairs,
        "bag_size_component_identities_checked": bag_size_component_identities,
        "refined_coefficient": "s_i+(11/6)*n_i-(11/6-sqrt(2))",
        "only_singular_pair": str(singular_pairs[0]),
        "per_bag_saving": "(11/6)-sqrt(2)",
    }


def square(poly: Poly) -> Poly:
    return poly_mul(poly, poly)


def discriminant(quadratic: Poly) -> Fraction:
    padded = list(quadratic) + [Fraction(0)] * (3 - len(quadratic))
    return padded[1] ** 2 - 4 * padded[0] * padded[2]


def audit_one_site_edge(max_endpoint_count: int) -> dict[str, int | str]:
    pairs = 0
    zero_discriminant_cases = 0
    for a in range(max_endpoint_count + 1):
        for b in range(max_endpoint_count + 1):
            k = a + b
            n_total = k + 2
            d = a - b - 1
            u = Fraction(d, n_total)
            v = Fraction(
                2 * d * d - n_total * (n_total - 1),
                n_total * (n_total + 1),
            )
            one_minus_uc = (Fraction(1), -u)
            real_numerator = (u, -Fraction(1 + v, 2))
            imaginary_square = poly_scale(
                (Fraction(1), Fraction(0), Fraction(-1)),
                Fraction((1 - v) ** 2, 4),
            )
            delta = poly_sub(
                poly_sub(square(one_minus_uc), square(real_numerator)),
                imaginary_square,
            )
            f_star = poly_sub(
                poly_scale(delta, 2 * (n_total + 1)),
                poly_scale(square(one_minus_uc), 3),
            )

            leading_numerator = (
                8 * a * a * b
                + 9 * a * a
                + 8 * a * b * b
                + 30 * a * b
                + 24 * a
                + b * b
                + 4 * b
                + 3
            )
            expected_leading = Fraction(leading_numerator, (k + 2) ** 2)
            padded = list(f_star) + [Fraction(0)] * (3 - len(f_star))
            assert padded[2] == expected_leading
            assert padded[2] > 0

            if a == 0:
                expected = poly_scale(
                    square((Fraction(b), Fraction(b + 3))),
                    Fraction(b + 1, (b + 2) ** 2 * (b + 3)),
                )
                assert f_star == expected
                zero_discriminant_cases += 1
            else:
                expected_discriminant = -Fraction(
                    32
                    * a
                    * (2 * a + 1) ** 2
                    * (b + 1)
                    * (2 * b + 3) ** 2,
                    (k + 2) ** 4 * (k + 3),
                )
                assert discriminant(f_star) == expected_discriminant
                assert expected_discriminant < 0
            pairs += 1

    # The elementary conversion from the squared-moment estimate to
    # 1-|m| >= alpha/n has one exceptional sharp case n=1.  For n>=2 it
    # follows from 3/[4(n+2)] >= alpha/n.  The latter is increasing in n,
    # so this exact check at n=2 proves the whole tail after squaring.
    n = 2
    rational_lower_bound = Fraction(3 * n, 4 * (n + 2))
    assert 2 * (1 - rational_lower_bound) ** 2 < 1

    return {
        "endpoint_pairs_checked": pairs,
        "square_boundary_cases_a_zero": zero_discriminant_cases,
        "sharp_one_site_factor": "2+sqrt(2)",
    }


def audit_refined_global_bookkeeping(max_size: int) -> dict[str, int | str]:
    c_zero = SqrtTwo(Fraction(11, 6), Fraction(-1))
    checked = 0
    for size in range(3, max_size + 1):
        for ell in range(3, size + 1):
            for excess in range(size - ell + 1):
                total_n = size - excess
                bag_bound = (
                    Fraction(size)
                    + Fraction(11 * total_n, 6)
                    - ell * c_zero
                )
                edge_bound = Fraction(2 * total_n + ell, 3)
                expected = SqrtTwo(
                    Fraction(7 * size - 3 * ell - 5 * excess, 2),
                    Fraction(ell),
                )
                assert bag_bound + edge_bound == expected
                checked += 1
    return {
        "parameter_triples_checked": checked,
        "bag_total": "s+(11/6)*(s-Delta)-(11/6-sqrt(2))*ell",
        "edge_total": "(2/3)*(s-Delta)+(1/3)*ell",
        "combined_bound": "(7/2)*s-(3/2-sqrt(2))*ell-(5/2)*Delta",
    }


def audit_sharp_symmetric_edge(max_endpoint_count: int) -> dict[str, int | str]:
    """Check r_n r_m <= (n+m+1)/(n+m+4) after exact squaring."""

    checked = 0
    equality_cases: list[tuple[int, int]] = []
    smallest_positive: int | None = None
    for left in range(1, max_endpoint_count + 1):
        for right in range(1, max_endpoint_count + 1):
            endpoint_sum = left + right
            cross_difference = (
                (endpoint_sum + 1) ** 2
                * (2 * left + 4)
                * (2 * right + 4)
                - (2 * left + 1)
                * (2 * right + 1)
                * (endpoint_sum + 4) ** 2
            )
            positive_expansion = (
                3 * (2 * endpoint_sum + 5) * (left - right) ** 2
            )
            assert cross_difference == positive_expansion
            assert cross_difference >= 0
            if cross_difference == 0:
                equality_cases.append((left, right))
            else:
                smallest_positive = (
                    cross_difference
                    if smallest_positive is None
                    else min(smallest_positive, cross_difference)
                )
            checked += 1
    assert equality_cases == [
        (value, value) for value in range(1, max_endpoint_count + 1)
    ]
    assert smallest_positive is not None
    return {
        "endpoint_pairs_checked": checked,
        "equality_cases": str(equality_cases),
        "smallest_positive_cross_difference": str(smallest_positive),
        "conclusion": "edge radial ratio <= (n_left+n_right+1)/3",
    }


TRIANGLE_TYPES: dict[str, dict[str, Poly | Fraction]] = {
    "-": {
        "h": (Fraction(1), Fraction(-1)),
        "eta": (Fraction(2), Fraction(-2)),
        "t": Fraction(-1),
        "c": (Fraction(1, 2), Fraction(-1), Fraction(1, 2)),
    },
    "0": {
        "h": (Fraction(1), Fraction(1, 3)),
        "eta": (Fraction(2, 3), Fraction(2, 3)),
        "t": Fraction(1, 3),
        "c": (
            Fraction(1, 2),
            Fraction(1, 3),
            Fraction(-1, 2),
            Fraction(-1, 3),
        ),
    },
    "+": {
        "h": (Fraction(1), Fraction(1)),
        "eta": (Fraction(1), Fraction(1)),
        "t": Fraction(1),
        "c": (
            Fraction(1),
            Fraction(1, 2),
            Fraction(-5, 4),
            Fraction(-1, 2),
            Fraction(1, 4),
        ),
    },
    "L": {
        "h": (Fraction(1), Fraction(1, 2)),
        "eta": (Fraction(1, 2), Fraction(1)),
        "t": Fraction(1, 2),
        "c": (
            Fraction(1, 2),
            Fraction(1, 2),
            Fraction(-5, 8),
            Fraction(-3, 8),
        ),
    },
}

TRIANGLE_LABELS = ("-", "0", "+", "L")
TRIANGLE_K: Poly = (
    Fraction(1, 2),
    Fraction(0),
    Fraction(-1, 4),
    Fraction(-1, 4),
)
TRIANGLE_GLOBAL: Poly = (
    Fraction(0),
    Fraction(3, 2),
    Fraction(0),
    Fraction(-3, 2),
)


def product_except(
    counts: tuple[int, int, int, int],
    powers: dict[str, Poly],
    excluded_label: str,
) -> Poly:
    out: Poly = (Fraction(1),)
    for count, label in zip(counts, TRIANGLE_LABELS):
        if label == excluded_label:
            h = TRIANGLE_TYPES[label]["h"]
            assert isinstance(h, tuple)
            out = poly_mul(out, poly_pow(h, count - 1))
        else:
            out = poly_mul(out, powers[label])
    return out


def triangle_slacks(
    counts: tuple[int, int, int, int]
) -> tuple[Fraction, Fraction]:
    powers: dict[str, Poly] = {}
    full: Poly = (Fraction(1),)
    for count, label in zip(counts, TRIANGLE_LABELS):
        h = TRIANGLE_TYPES[label]["h"]
        assert isinstance(h, tuple)
        powers[label] = poly_pow(h, count)
        full = poly_mul(full, powers[label])

    residual: Poly = (Fraction(0),)
    stein_sum = Fraction(0)
    for count, label in zip(counts, TRIANGLE_LABELS):
        if count == 0:
            continue
        other = product_except(counts, powers, label)
        eta = TRIANGLE_TYPES[label]["eta"]
        kernel = TRIANGLE_TYPES[label]["c"]
        assert isinstance(eta, tuple)
        assert isinstance(kernel, tuple)
        residual = poly_add(
            residual,
            poly_scale(poly_mul(eta, other), count),
        )
        stein_sum += count * integrate(poly_mul(kernel, other))

    original = integrate(
        poly_add(
            poly_mul(TRIANGLE_K, residual),
            poly_mul(TRIANGLE_GLOBAL, full),
        )
    )
    return original, stein_sum


def compositions(total: int) -> Iterable[tuple[int, int, int, int]]:
    for first in range(total + 1):
        for second in range(total - first + 1):
            for third in range(total - first - second + 1):
                yield first, second, third, total - first - second - third


def beta_moment(a_count: int, leaf_count: int) -> Fraction:
    weight = poly_mul(
        poly_pow((Fraction(1), Fraction(-1)), a_count + 1),
        poly_pow((Fraction(1), Fraction(1, 2)), leaf_count),
    )
    return integrate(weight)


def audit_triangle_local(
    max_total_count: int, max_beta_count: int
) -> dict[str, int | str]:
    compositions_checked = 0
    smallest_positive: Fraction | None = None
    equality_cases: list[tuple[int, int, int, int]] = []
    for total in range(max_total_count + 1):
        for counts in compositions(total):
            original, stein = triangle_slacks(counts)
            assert original == stein
            assert original >= 0
            if original == 0:
                equality_cases.append(counts)
            else:
                smallest_positive = (
                    original
                    if smallest_positive is None
                    else min(smallest_positive, original)
                )
            compositions_checked += 1
    assert equality_cases == [(0, 0, 0, 0)]
    assert smallest_positive is not None

    recurrences_checked = 0
    target_checks = 0
    excess_checks = 0
    for a_count in range(max_beta_count + 1):
        moments = [
            beta_moment(a_count, leaf_count)
            for leaf_count in range(max_beta_count + 2)
        ]
        for leaf_count in range(1, max_beta_count + 1):
            left = (leaf_count + a_count + 2) * moments[leaf_count + 1]
            right = (
                Fraction(4 * leaf_count + a_count + 3, 2)
                * moments[leaf_count]
                - Fraction(3 * leaf_count, 4) * moments[leaf_count - 1]
            )
            assert left == right
            recurrences_checked += 1

            ratio = moments[leaf_count + 1] / moments[leaf_count]
            target = Fraction(2 * leaf_count - a_count, 3 * leaf_count)
            assert ratio >= target
            target_checks += 1

            weight = poly_mul(
                poly_pow((Fraction(1), Fraction(-1)), a_count + 1),
                poly_pow((Fraction(1), Fraction(1, 2)), leaf_count),
            )
            linear = (
                Fraction(a_count + leaf_count, 2),
                Fraction(3 * leaf_count, 4),
            )
            assert integrate(poly_mul(weight, linear)) >= 0

            if leaf_count >= 2 * a_count + 2:
                offset = leaf_count - 2 * a_count - 2
                numerator = (
                    18 * a_count * a_count * offset
                    + 36 * a_count * a_count
                    + 18 * a_count * offset * offset
                    + 78 * a_count * offset
                    + 60 * a_count
                    + 5 * offset**3
                    + 29 * offset * offset
                    + 52 * offset
                    + 28
                )
                denominator = (
                    12
                    * leaf_count
                    * (leaf_count + a_count + 2)
                    * (2 * leaf_count - 2 - a_count)
                )
                assert Fraction(numerator, denominator) > 0
                excess_checks += 1

    return {
        "endpoint_compositions_checked": compositions_checked,
        "only_zero_slack_case": str(equality_cases[0]),
        "smallest_positive_slack": fraction_text(smallest_positive),
        "beta_recurrences_checked": recurrences_checked,
        "beta_ratio_targets_checked": target_checks,
        "induction_excesses_checked": excess_checks,
    }


def cycle_length(graph: nx.Graph) -> int:
    cycles = nx.cycle_basis(graph)
    assert len(cycles) == 1
    return len(cycles[0])


def audit_small_graphs(max_vertices: int) -> dict[str, int | str]:
    checked = 0
    maximum_rho = Fraction(-10**9)
    maximum_graph6 = ""
    for graph in nx.graph_atlas_g():
        size = graph.number_of_nodes()
        if size < 3 or size > max_vertices:
            continue
        if not nx.is_connected(graph) or graph.number_of_edges() != size:
            continue
        coefficients, _ = flow_polynomial(graph)
        area, radial = evaluate_at_half(coefficients)
        assert area > 0
        rho = radial / area
        ell = cycle_length(graph)
        cycle_vertices = set(nx.cycle_basis(graph)[0])
        rooted_component_count = sum(
            1
            for left, right in graph.edges()
            if (left in cycle_vertices) != (right in cycle_vertices)
        )
        excess_branch_vertices = size - ell - rooted_component_count
        assert excess_branch_vertices >= 0
        theorem_bound = SqrtTwo(
            Fraction(
                7 * size - 3 * ell - 5 * excess_branch_vertices,
                2,
            ),
            Fraction(ell),
        )
        assert (theorem_bound - rho).sign() >= 0
        sharp_target = size + int(ell == 3)
        assert rho <= sharp_target
        if rho > maximum_rho:
            maximum_rho = rho
            maximum_graph6 = nx.to_graph6_bytes(
                graph, header=False
            ).decode("ascii").strip()
        checked += 1
    return {
        "connected_simple_unicyclic_graphs_checked": checked,
        "maximum_vertices": max_vertices,
        "maximum_rho": fraction_text(maximum_rho),
        "one_maximizer_graph6": maximum_graph6,
    }


def audit_lrc_threshold() -> dict[str, int | str]:
    """Audit the exact algebraic threshold after the girth saving."""

    c_zero = SqrtTwo(Fraction(3, 2), Fraction(-1))

    def margin(size: int) -> SqrtTwo:
        denominator_bound = (
            Fraction(11 * size, 2) - 3 * c_zero
        )
        return (2 * size + 1) ** 2 - 20 * denominator_bound

    margin_26 = margin(26)
    margin_27 = margin(27)
    assert margin_26 == SqrtTwo(Fraction(39), Fraction(-60))
    assert margin_26.sign() < 0
    assert margin_27 == SqrtTwo(Fraction(145), Fraction(-60))
    assert margin_27.sign() > 0
    assert 8 * 13 - 102 > 0
    return {
        "first_integer_core_size_certified_by_this_comparison": 27,
        "corresponding_speed_count": 54,
        "margin_at_27": margin_27.text(),
        "margin_at_26": margin_26.text(),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-endpoint-count", type=int, default=12)
    parser.add_argument("--max-triangle-count", type=int, default=12)
    parser.add_argument("--max-beta-count", type=int, default=24)
    parser.add_argument("--max-transfer-length", type=int, default=8)
    parser.add_argument("--max-edge-sum", type=int, default=100)
    parser.add_argument("--max-vertices", type=int, default=6)
    parser.add_argument(
        "--output",
        type=Path,
        default=SCRIPT_DIR / "unicyclic_linear_summary.json",
    )
    args = parser.parse_args()
    if min(
        args.max_endpoint_count,
        args.max_triangle_count,
        args.max_beta_count,
        args.max_transfer_length,
        args.max_edge_sum,
        args.max_vertices,
    ) < 1:
        parser.error("all bounds must be positive")
    if args.max_vertices < 3:
        parser.error("--max-vertices must be at least 3")
    if args.max_edge_sum < 2:
        parser.error("--max-edge-sum must be at least 2")

    report = {
        "arithmetic": "exact integers, Fraction, and Q(sqrt(2))",
        "scope": (
            "finite audit of proof identities; the all-size theorem is "
            "proved in the accompanying manuscript"
        ),
        "transfer_split": audit_transfer_split(args.max_transfer_length),
        "bag_cone_17_over_6": audit_bag_cone(args.max_endpoint_count),
        "additive_bag_cone": audit_additive_bag_cone(
            args.max_endpoint_count
        ),
        "sharp_one_site_edge": audit_one_site_edge(args.max_endpoint_count),
        "sharp_symmetric_edge_charge": audit_sharp_symmetric_edge(
            args.max_endpoint_count
        ),
        "refined_global_bookkeeping": audit_refined_global_bookkeeping(
            args.max_edge_sum
        ),
        "triangle_one_decorated_vertex": audit_triangle_local(
            args.max_triangle_count, args.max_beta_count
        ),
        "small_graph_atlas": audit_small_graphs(args.max_vertices),
        "balanced_power_lrc_threshold": audit_lrc_threshold(),
        "global_bound": {
            "rho_upper_bound": (
                "(7/2)*s-(3/2-sqrt(2))*cycle_length"
                "-(5/2)*excess_branch_vertices"
            ),
            "uniform_constant": "7/2",
        },
        "status": "PASS",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
