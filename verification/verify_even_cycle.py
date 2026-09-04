#!/usr/bin/env python3
"""Exact verifier for the strict coefficient-one theorem on even cycles.

The proof combines Boolean summation by parts with a two-state transfer cone.
All polynomial positivity checks use Newton coefficients, so they certify all
nonnegative integer endpoint counts rather than a bounded grid.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from even_cycle_core import (  # noqa: E402
    expected_cycle_quantities,
    local_mass,
)


Matrix = tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]
I2: Matrix = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
ZERO: Matrix = ((Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)))


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(left[i][j] + right[i][j] for j in range(2))
        for i in range(2)
    )  # type: ignore[return-value]


def multiply(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum(left[i][h] * right[h][j] for h in range(2)) for j in range(2))
        for i in range(2)
    )  # type: ignore[return-value]


def trace(matrix: Matrix) -> Fraction:
    return matrix[0][0] + matrix[1][1]


def local(a: int, c: int, selected: bool = False) -> tuple[Matrix, Matrix, Fraction]:
    """Normalized even transfer, atom charge, and adverse scalar charge."""
    assert a >= 0 and c >= 0 and (not selected or c >= 1)
    x = 2 * a + 3
    y = 2 * c + 1
    n: Matrix = (
        (Fraction(1), Fraction(x + 2, y)),
        (Fraction(y + 2, x), Fraction(1)),
    )
    k: Matrix = (
        (
            Fraction(
                (4 * a + 10) * c * c
                + (8 * a * a + 16 * a + 14) * c
                + 2 * a * a - a - 3,
                x * y,
            ),
            Fraction(4 * a * a + 13 * a + 9 + (2 * a + 8) * c, y),
        ),
        (
            Fraction(2 * c * c + (4 * a + 2) * c + 5 * a - 3, x),
            Fraction(4 * a * a + 7 * a + 3 + (2 * a + 4) * c, x),
        ),
    )
    lam = Fraction(2 * a + c) + Fraction(2 * (a + c + 3), x)
    if selected:
        predecessor, _, _ = local(a, c - 1, False)
        ratio = Fraction(a + c + 3, 2 * c + 1)
        k = tuple(
            tuple(k[i][j] + c * (n[i][j] - ratio * predecessor[i][j]) for j in range(2))
            for i in range(2)
        )  # type: ignore[assignment]
        lam += c * (1 - ratio)
    return n, k, lam


def local_factor(a: int, c: int) -> Fraction:
    second_sine_moment = Fraction(
        (2 * a + 3) * (2 * c + 1),
        (a + c + 2) * (a + c + 3),
    )
    return local_mass(a, c) * second_sine_moment / 2


def check_local_normalization() -> int:
    """Audit the fixed basis and odd-scalar normalization by raw expansion.

    Expand P(t)=(1-t)^a(1+t)^c and integrate monomials against arcsine
    measure. This path does not use the closed local Jacobi moments.
    """
    basis: Matrix = ((Fraction(1), Fraction(-1)), (Fraction(-1), Fraction(-1)))
    inverse: Matrix = tuple(tuple(value / 2 for value in row) for row in basis)

    def moment(degree: int) -> Fraction:
        return Fraction(0) if degree % 2 else Fraction(comb(degree, degree // 2), 2**degree)

    def raw(a: int, c: int) -> tuple[Matrix, Matrix, Fraction, Fraction]:
        coefficients = [
            sum((-1)**j * comb(a, j) * comb(c, d - j)
                for j in range(max(0, d - c), min(a, d) + 1))
            for d in range(a + c + 1)
        ]
        base = [sum(coef * moment(d + h) for d, coef in enumerate(coefficients)) for h in range(4)]
        g = [base[h] - base[h + 1] for h in range(3)]
        b = [
            (1 + 2 * a + c) * g[h] - base[h + 1]
            + sum(d * coef * (moment(d - 1 + h) - moment(d + 1 + h))
                  for d, coef in enumerate(coefficients) if d)
            for h in range(3)
        ]
        # B[f]=[[-E(t^2 f), E(t f)],[-E(t f), E(f)]].
        transfer: Matrix = ((-g[2], g[1]), (-g[1], g[0]))
        # The marked cycle edge retains only the first column of B[g].
        charge: Matrix = ((-b[2] - g[2], b[1]), (-b[1] - g[1], b[0]))
        alpha = g[2] - g[0]
        beta = b[2] - b[0] + alpha
        return transfer, charge, alpha, beta

    checked = 0
    for a, c in product(range(8), repeat=2):
        transfer, charge, alpha, beta = raw(a, c)
        factor = local_factor(a, c)
        for selected in (False, True):
            if selected and not c:
                continue
            marked, scalar = charge, beta
            if selected:
                predecessor, _, old_alpha, _ = raw(a, c - 1)
                marked = add(charge, tuple(
                    tuple(c * (transfer[i][j] - predecessor[i][j]) for j in range(2))
                    for i in range(2)
                ))
                scalar += c * (alpha - old_alpha)
            n, k, lam = local(a, c, selected)
            for raw_matrix, normalized in ((transfer, n), (marked, k)):
                conjugated = multiply(multiply(inverse, raw_matrix), basis)
                assert conjugated == tuple(tuple(factor * value for value in row) for row in normalized)
            assert alpha == -2 * factor
            assert scalar == -2 * factor * lam
            checked += 1
    return checked


def charge_product(rows: tuple[tuple[Matrix, Matrix, Fraction], ...]) -> Fraction:
    answer = Fraction(0)
    for marked in range(len(rows)):
        matrix = I2
        for index, (n, k, _) in enumerate(rows):
            matrix = multiply(matrix, k if index == marked else n)
        answer += trace(matrix)
    return answer


def transfer_atom(
    minus: tuple[int, ...], plus: tuple[int, ...], selected: tuple[int, ...]
) -> Fraction:
    rows = tuple(local(a, c, i in selected) for i, (a, c) in enumerate(zip(minus, plus)))
    normalized = charge_product(rows) + (-2) ** len(rows) * sum(
        (row[2] for row in rows), Fraction(0)
    )
    scale = Fraction(1)
    for a, c in zip(minus, plus):
        scale *= local_factor(a, c)
    return scale * normalized


def raw_atom(
    minus: tuple[int, ...], plus: tuple[int, ...], selected: tuple[int, ...]
) -> Fraction:
    area, _, _, _, slack = expected_cycle_quantities(minus, plus)
    mass = Fraction(1)
    for a, c in zip(minus, plus):
        mass *= local_mass(a, c)
    value = mass * slack
    for index in selected:
        predecessor = list(plus)
        predecessor[index] -= 1
        old_area = expected_cycle_quantities(minus, tuple(predecessor))[0]
        old_mass = Fraction(1)
        for a, c in zip(minus, predecessor):
            old_mass *= local_mass(a, c)
        value += plus[index] * (mass * area - old_mass * old_area)
    return value


def power_charge(n: Matrix, k: Matrix, length: int) -> tuple[Matrix, Matrix]:
    product_matrix = I2
    charge = ZERO
    for _ in range(length):
        charge = add(multiply(charge, n), multiply(product_matrix, k))
        product_matrix = multiply(product_matrix, n)
    return product_matrix, charge


EMPTY_N, EMPTY_K, _ = local(0, 0)


def block(a: int, c: int, selected: bool, run: int) -> tuple[Matrix, Matrix]:
    run_n, run_k = power_charge(EMPTY_N, EMPTY_K, run)
    n, k, _ = local(a, c, selected)
    return multiply(run_n, n), add(multiply(run_k, n), multiply(run_n, k))


def compose(left: tuple[Matrix, Matrix], right: tuple[Matrix, Matrix]) -> tuple[Matrix, Matrix]:
    return (
        multiply(left[0], right[0]),
        add(multiply(left[1], right[0]), multiply(left[0], right[1])),
    )


def newton_1d(values: list[Fraction]) -> tuple[Fraction, ...]:
    row = list(values)
    coefficients = []
    while row:
        coefficients.append(row[0])
        row = [row[i + 1] - row[i] for i in range(len(row) - 1)]
    return tuple(coefficients)


def newton_2d(function, degree: int = 7) -> tuple[tuple[Fraction, ...], ...]:
    # A priori: after multiplication by xy (unselected) or xy(y-2)
    # (selected), N, K, and lambda are polynomials of bidegree <=(3,4).
    # In the selected predecessor term the denominator cancels as
    # xy(y-2)*r*N_prev = (a+c+3)*[[x(y-2),x(x+2)],
    #                                          [y(y-2),x(y-2)]].
    # Fixed left/right matrices and shifts preserve these bounds.
    # Thus a 4-by-5 grid suffices; the larger grid only adds checks.
    assert degree >= 4
    values = [[function(a, c) for c in range(degree + 1)] for a in range(degree + 1)]
    return tuple(
        tuple(
            sum(
                (-1) ** (i - p + j - q)
                * comb(i, p)
                * comb(j, q)
                * values[p][q]
                for p in range(i + 1)
                for q in range(j + 1)
            )
            for j in range(degree + 1)
        )
        for i in range(degree + 1)
    )


def certify_2d(label: str, function, degree: int = 7) -> tuple[str, int, Fraction, Fraction, int, int]:
    coefficients = newton_2d(function, degree)
    support = [value for row in coefficients for value in row if value]
    negatives = [value for value in support if value < 0]
    assert not negatives, (label, negatives[:10])
    assert all(coefficients[degree][j] == 0 for j in range(degree + 1))
    assert all(coefficients[i][degree] == 0 for i in range(degree + 1))
    assert coefficients[0][0] > 0
    maximum_a_degree = max(i for i, row in enumerate(coefficients) if any(row))
    maximum_c_degree = max(
        j for j in range(degree + 1) if any(coefficients[i][j] for i in range(degree + 1))
    )
    assert maximum_a_degree <= 3 and maximum_c_degree <= 4
    return label, len(support), min(support), max(support), maximum_a_degree, maximum_c_degree


def certify_1d(label: str, function, degree: int = 7) -> tuple[str, int, Fraction, Fraction, int, int]:
    # On c=0, multiplication by x clears N and K with degree at most 3.
    assert degree >= 3
    coefficients = newton_1d([function(index) for index in range(degree + 1)])
    support = [value for value in coefficients if value]
    negatives = [value for value in support if value < 0]
    assert not negatives, (label, negatives[:10])
    assert coefficients[-1] == 0
    assert coefficients[0] > 0
    maximum_degree = max(i for i, value in enumerate(coefficients) if value)
    assert maximum_degree <= 3
    return label, len(support), min(support), max(support), maximum_degree, 0


def matrix_certificates() -> list[tuple[str, int, Fraction, Fraction, int, int]]:
    certificates = []

    def denominator(a: int, c: int, selected: bool) -> int:
        value = (2 * a + 3) * (2 * c + 1)
        if selected:
            value *= 2 * c - 1
        return value

    families = (
        ("unselected-cpos", False, 0, 1),
        ("selected", True, 0, 1),
    )
    for name, selected, a_shift, c_shift in families:
        for run in (0, 1):
            for i in range(2):
                for j in range(2):
                    certificates.append(
                        certify_2d(
                            f"{name}-run{run}-{i}{j}",
                            lambda u, v, run=run, i=i, j=j, selected=selected: Fraction(
                                denominator(u + a_shift, v + c_shift, selected)
                            )
                            * block(u + a_shift, v + c_shift, selected, run)[1][i][j],
                        )
                    )

    for run in (0, 1):
        for i in range(2):
            for j in range(2):
                certificates.append(
                    certify_1d(
                        f"unselected-czero-run{run}-{i}{j}",
                        lambda u, run=run, i=i, j=j: Fraction(2 * (u + 2) + 3)
                        * block(u + 2, 0, False, run)[1][i][j],
                    )
                )

    bad_blocks = (block(1, 0, False, 0), block(1, 0, False, 1))
    following_families = (
        ("unselected-cpos", False, 0, 1),
        ("selected", True, 0, 1),
    )
    for bad_index, bad in enumerate(bad_blocks):
        for name, selected, a_shift, c_shift in following_families:
            for run in (0, 1):
                for i in range(2):
                    for j in range(2):
                        certificates.append(
                            certify_2d(
                                f"bad{bad_index}-{name}-run{run}-{i}{j}",
                                lambda u, v, bad=bad, selected=selected, run=run, i=i, j=j: Fraction(
                                    denominator(u + a_shift, v + c_shift, selected)
                                )
                                * compose(
                                    bad,
                                    block(u + a_shift, v + c_shift, selected, run),
                                )[1][i][j],
                            )
                        )
        for run in (0, 1):
            for i in range(2):
                for j in range(2):
                    certificates.append(
                        certify_1d(
                            f"bad{bad_index}-unselected-czero-run{run}-{i}{j}",
                            lambda u, bad=bad, run=run, i=i, j=j: Fraction(2 * (u + 2) + 3)
                            * compose(bad, block(u + 2, 0, False, run))[1][i][j],
                        )
                    )

    # The selected scalar is favorable on an even cycle.
    certificates.append(
        certify_2d(
            "selected-lambda",
            lambda u, v: Fraction(
                denominator(u, v + 1, True)
            )
            * local(u, v + 1, True)[2],
        )
    )
    return certificates


def main() -> None:
    normalization_checks = check_local_normalization()
    # Empty bags are not terminal states in the nonempty-bag cone lemma.
    assert EMPTY_K == ((Fraction(-1), Fraction(9)), (Fraction(-1), Fraction(1)))
    for a in range(5):
        for c in range(1, 6):
            assert local_factor(a, c - 1) / local_factor(a, c) == Fraction(a + c + 3, 2 * c + 1)
    raw_checks = 0
    test_rows = (
        ((0, 0, 0, 0), (0, 1, 2, 0)),
        ((1, 0, 2, 1), (1, 2, 1, 3)),
        ((0, 1, 0, 2, 1, 0), (1, 1, 2, 1, 1, 3)),
    )
    for minus, plus in test_rows:
        support = tuple(i for i, count in enumerate(plus) if count)
        for mask in product((0, 1), repeat=len(support)):
            selected = tuple(i for i, flag in zip(support, mask) if flag)
            assert transfer_atom(minus, plus, selected) == raw_atom(minus, plus, selected)
            raw_checks += 1

    # Empty-run recurrence, including the two exceptional one-minus blocks.
    recurrence_checks = 0
    for a in range(5):
        for c in range(5):
            for selected in (False, True):
                if selected and c == 0:
                    continue
                n = local(a, c, selected)[0]
                for run in range(7):
                    left = block(a, c, selected, run + 2)[1]
                    right = add(
                        add(
                            tuple(tuple(2 * value for value in row) for row in block(a, c, selected, run + 1)[1]),  # type: ignore[arg-type]
                            tuple(tuple(4 * value for value in row) for row in block(a, c, selected, run)[1]),  # type: ignore[arg-type]
                        ),
                        tuple(
                            tuple(4 * value for value in row)
                            for row in multiply(power_charge(EMPTY_N, EMPTY_K, run)[0], n)
                        ),  # type: ignore[arg-type]
                    )
                    assert left == right
                    recurrence_checks += 1

    single_minus = [block(1, 0, False, run)[1] for run in range(4)]
    assert single_minus[0][0][0] < 0
    assert single_minus[1][1][0] < 0
    assert all(value > 0 for matrix in single_minus[2:] for row in matrix for value in row)

    bad_blocks = (block(1, 0, False, 0), block(1, 0, False, 1))
    pair_checks = 0
    for left in bad_blocks:
        for right in bad_blocks:
            assert all(value > 0 for row in compose(left, right)[1] for value in row)
            pair_checks += 1
    triple_checks = 0
    for indices in product((0, 1), repeat=3):
        grouped = compose(compose(bad_blocks[indices[0]], bad_blocks[indices[1]]), bad_blocks[indices[2]])
        assert all(value > 0 for row in grouped[1] for value in row)
        triple_checks += 1

    certificates = matrix_certificates()
    print(f"local_basis_and_scalar_normalization_checks={normalization_checks}")
    print(f"raw_atom_transfer_checks={raw_checks}")
    print(f"empty_run_recurrence_checks={recurrence_checks}")
    print(f"bad_pair_checks={pair_checks}")
    print(f"bad_triple_checks={triple_checks}")
    print(f"newton_certificate_families={len(certificates)}")
    print("newton_prior_degree_bounds=(3,4); minus_only_degree_bound=3")
    print(f"newton_nonzero_coefficients={sum(row[1] for row in certificates)}")
    print(f"newton_max_bidegree=({max(row[4] for row in certificates)},{max(row[5] for row in certificates)})")
    print(f"newton_coefficient_range=[{min(row[2] for row in certificates)},{max(row[3] for row in certificates)}]")
    print("PASS_EVEN_CYCLE_SHARP_BOUNDARY")


if __name__ == "__main__":
    main()
