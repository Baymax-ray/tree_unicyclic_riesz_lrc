#!/usr/bin/env python3
"""Exact moment kernel used by the even-cycle certificate verifier."""

from __future__ import annotations

from fractions import Fraction
from math import factorial


def product(values) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def local_moments(minus: int, plus: int) -> tuple[Fraction, Fraction, Fraction]:
    """Return the first three normalized Jacobi moments."""

    total = minus + plus + 2
    mean = Fraction(plus - minus - 1, total)
    variance = Fraction(
        (2 * plus + 1) * (2 * minus + 3), total * total * (total + 1)
    )
    return Fraction(1), mean, mean * mean + variance


def local_mass(minus: int, plus: int) -> Fraction:
    """Arcsine integral of ``(1-x)^(minus+1)(1+x)^plus``."""

    return Fraction(
        2 ** (minus + plus + 1)
        * factorial(2 * plus)
        * factorial(2 * minus + 2),
        4**plus
        * factorial(plus)
        * 4 ** (minus + 1)
        * factorial(minus + 1)
        * factorial(minus + plus + 1),
    )


def kernel_terms(length: int):
    """Return the signed monomials of the exact cycle kernel."""

    terms = []
    for mask in range(1 << length):
        exponents = [0] * length
        radial_degree = mask.bit_count()
        for edge in range(length):
            if mask & (1 << edge):
                exponents[edge] += 1
                exponents[(edge + 1) % length] += 1
        terms.append(((-1) ** radial_degree, radial_degree, tuple(exponents)))
    sign = (-1) ** length
    for mask in range(1 << length):
        exponents = tuple(2 if mask & (1 << index) else 0 for index in range(length))
        terms.append((sign * (-1) ** mask.bit_count(), length, exponents))
    return tuple(terms)


def expected_cycle_quantities(
    minus: tuple[int, ...], plus: tuple[int, ...]
) -> tuple[Fraction, Fraction, Fraction, Fraction, Fraction]:
    """Return normalized area, radial kernel, duals, and sharp slack."""

    length = len(minus)
    assert len(plus) == length
    moments = tuple(local_moments(minus[i], plus[i]) for i in range(length))
    area = Fraction(0)
    radial_kernel = Fraction(0)
    plus_derivative = Fraction(0)
    minus_derivative = Fraction(0)
    for coefficient, radial_degree, exponents in kernel_terms(length):
        base = coefficient * product(
            moments[i][exponents[i]] for i in range(length)
        )
        area += base
        radial_kernel -= radial_degree * base
        for i, exponent in enumerate(exponents):
            if not exponent:
                continue
            others = coefficient * exponent * product(
                moments[j][exponents[j]] for j in range(length) if j != i
            )
            plus_derivative += others * (
                moments[i][exponent - 1] + moments[i][exponent]
            )
            minus_derivative += others * (
                moments[i][exponent - 1] - moments[i][exponent]
            )
    gamma_plus = length * area - plus_derivative
    gamma_minus = length * area + minus_derivative
    radial_count = sum(2 * minus[i] + plus[i] for i in range(length))
    sharp_slack = radial_count * area + gamma_plus - radial_kernel
    return area, radial_kernel, gamma_plus, gamma_minus, sharp_slack
