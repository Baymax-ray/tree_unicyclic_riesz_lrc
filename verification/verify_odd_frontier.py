#!/usr/bin/env python3
"""Exact checks for the odd-cycle symmetrizing gauge and shell no-go.

The gauge identities are all rational after squaring.  The final section
reproduces an exact genuine-positive q=5 counterexample to monotonicity of
the normalized transition-shell ratios.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify_even_cycle as core  # noqa: E402
import markov_shell_core as layers  # noqa: E402


def scale_columns(matrix, left: Fraction, right: Fraction):
    return (
        (matrix[0][0] * left, matrix[0][1] * right),
        (matrix[1][0] * left, matrix[1][1] * right),
    )


def scale_rows(matrix, top: Fraction, bottom: Fraction):
    return (
        (top * matrix[0][0], top * matrix[0][1]),
        (bottom * matrix[1][0], bottom * matrix[1][1]),
    )


def gauge_matrix(matrix, left: Fraction, right: Fraction):
    """diag(left,1)^(-1) matrix diag(right,1)."""
    return scale_rows(scale_columns(matrix, right, Fraction(1)), 1 / left, Fraction(1))


def odd_gauge_data(rows):
    """Return exact squared gauge data for an odd word.

    If q_i=u_i/v_i, the positive gauge satisfies w_i w_{i+1}=q_i.
    Every w_i is a rational multiple of the one radical sqrt(w_0^2), so
    all w_i^2 and beta_i=w_{i+1}/w_i are rational.
    """
    n = len(rows)
    assert n % 2 == 1
    q = tuple(row[0][0][1] / row[0][1][0] for row in rows)
    coefficients = [Fraction(1)]
    for i in range(n - 1):
        coefficients.append(q[i] / coefficients[-1])
    w0_square = q[-1] / coefficients[-1]
    w_squares = tuple(
        coefficient * coefficient * (w0_square if i % 2 == 0 else 1 / w0_square)
        for i, coefficient in enumerate(coefficients)
    )
    assert all(value > 0 for value in w_squares)
    assert all(w_squares[i] * w_squares[(i + 1) % n] == q[i] * q[i] for i in range(n))

    beta_squares = []
    for i in range(n):
        if i == n - 1:
            beta_squares.append(1 / (coefficients[-1] * coefficients[-1]))
        elif i % 2 == 0:
            beta_squares.append(
                coefficients[i + 1] * coefficients[i + 1]
                / (coefficients[i] * coefficients[i] * w0_square * w0_square)
            )
        else:
            beta_squares.append(
                coefficients[i + 1] * coefficients[i + 1] * w0_square * w0_square
                / (coefficients[i] * coefficients[i])
            )
    assert core.trace(((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))) == 2
    product_beta_square = Fraction(1)
    for value in beta_squares:
        product_beta_square *= value
    assert product_beta_square == 1

    # In the determinant-one normalization, both off-diagonal entries have
    # square u_i v_i.  Positivity therefore makes them equal.
    for i, row in enumerate(rows):
        u, v = row[0][0][1], row[0][1][0]
        assert u * u / q[i] == u * v
        assert v * v * q[i] == u * v
    return q, tuple(coefficients), w0_square, w_squares, tuple(beta_squares)


def rational_telescope_check():
    """Check coefficientwise diagonal invariance on one genuine word.

    The chosen endpoint ratios are squares, so the positive w_i themselves
    are rational and no algebraic-number library is needed.
    """
    labels = ((11, 0, False),) + ((0, 1, False),) * 4
    rows = tuple(core.local(*label) for label in labels)
    q, coefficients, w0_square, _, _ = odd_gauge_data(rows)
    assert q == (Fraction(225), Fraction(1), Fraction(1), Fraction(1), Fraction(1))
    assert w0_square == 225
    w0 = Fraction(15)
    gauges = tuple(
        coefficient * (w0 if i % 2 == 0 else 1 / w0)
        for i, coefficient in enumerate(coefficients)
    )
    assert gauges == (Fraction(15), Fraction(15), Fraction(1, 15), Fraction(15), Fraction(1, 15))
    assert all(gauges[i] * gauges[(i + 1) % 5] == q[i] for i in range(5))

    for index, row in enumerate(rows):
        transformed = gauge_matrix(row[0], gauges[index], gauges[(index + 1) % 5])
        assert transformed[0][1] == transformed[1][0] > 0

    checks = 0
    for marked in range(5):
        original = (core.I2,)
        transformed = (core.I2,)
        for index, row in enumerate(rows):
            matrix = row[1] if index == marked else row[0]
            original = layers.pmul(original, layers.lifted(matrix))
            gauged = gauge_matrix(matrix, gauges[index], gauges[(index + 1) % 5])
            transformed = layers.pmul(transformed, layers.lifted(gauged))
        for degree in range(6):
            assert original[degree][0][0] == transformed[degree][0][0]
            assert original[degree][1][1] == transformed[degree][1][1]
            checks += 2
    return checks


def shell_monotonicity_counterexample():
    labels = (
        (1, 2, False),
        (0, 5, True),
        (0, 1, True),
        (4, 0, False),
        (3, 0, False),
    )
    rows = tuple(core.local(*label) for label in labels)
    assert all(min(value for line in row[1] for value in line) > 0 for row in rows)
    delta = sum((row[2] for row in rows), Fraction(0))
    assert delta == Fraction(2092, 55)
    total = []
    for degree in (0, 2, 4):
        coefficient = Fraction(0)
        for marked in range(5):
            polynomial = (core.I2,)
            for index, row in enumerate(rows):
                polynomial = layers.pmul(
                    polynomial,
                    layers.lifted(row[1] if index == marked else row[0]),
                )
            coefficient += core.trace(polynomial[degree])
        total.append(coefficient)
    assert tuple(total) == (
        Fraction(2932, 55),
        Fraction(10249544, 1815),
        Fraction(136170092, 49005),
    )
    r0 = total[0] / (2 * delta)
    r1 = total[1] / (20 * delta)
    r2 = total[2] / (10 * delta)
    assert (r0, r1, r2) == (
        Fraction(733, 1046),
        Fraction(1281193, 172590),
        Fraction(34042523, 4659930),
    )
    assert r1 - r2 == Fraction(274844, 2329965) > 0
    return labels, (r0, r1, r2), r1 - r2


def main():
    gauge_words = (
        ((2, 1, True), (4, 0, False), (0, 3, True), (1, 2, False), (5, 1, True)),
        ((0, 1, True), (2, 0, False), (1, 1, False), (3, 2, True), (8, 1, False),
         (0, 4, False), (2, 3, True)),
    )
    for labels in gauge_words:
        odd_gauge_data(tuple(core.local(*label) for label in labels))
    telescope_checks = rational_telescope_check()
    labels, ratios, gap = shell_monotonicity_counterexample()
    print(f"odd_gauge_words={len(gauge_words) + 1}")
    print(f"coefficient_diagonal_telescope_checks={telescope_checks}")
    print(f"false_monotone_labels={labels}")
    print(f"false_monotone_ratios={ratios}")
    print(f"R1_minus_R2={gap}")
    print("PASS_ODD_CYCLE_FRONTIER_IDENTITIES")


if __name__ == "__main__":
    main()
