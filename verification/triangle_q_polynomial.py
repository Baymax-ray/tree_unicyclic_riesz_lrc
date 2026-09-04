#!/usr/bin/env python3
"""Derivative-based exact cross-check for the triangle lower atom ``Q_I``.

This implementation constructs the selected-coordinate derivatives directly
from normalized Jacobi moments. It shares area and slack with the primary
route, so it is not a fully independent evaluator. The standalone mixed
closure verifier separately reconstructs those quantities from the kernel.
"""

from __future__ import annotations

from fractions import Fraction

from triangle_conditional import local_moments
from verify_triangle_small_atoms import normalized_quantities


Triple = tuple[int, int, int]
Mask = tuple[int, int, int]


def exact_minus_derivative(minus: Triple, plus: Triple, index: int) -> Fraction:
    moments = [local_moments(minus[i], plus[i]) for i in range(3)]
    left = (index + 1) % 3
    right = (index + 2) % 3
    mean, second, _ = moments[index]
    left_mean, left_second, _ = moments[left]
    right_mean, right_second, _ = moments[right]
    other_distance = left_second + right_second - 2 * left_mean * right_mean
    return (
        (1 - right_second)
        * (mean - second - left_mean + mean * left_mean)
        + (1 - left_second)
        * (mean - second - right_mean + mean * right_mean)
        - (mean - second) * other_distance
    )


def exact_q(minus: Triple, plus: Triple, mask: Mask) -> Fraction:
    """Evaluate the sound atom lower bound with rational arithmetic."""

    area, slack = normalized_quantities(minus, plus)
    return (
        slack
        + sum(
            exact_minus_derivative(minus, plus, index)
            for index in range(3)
            if mask[index]
        )
        - sum(
            (minus[index] + 1) * area
            for index in range(3)
            if mask[index]
        )
    )
