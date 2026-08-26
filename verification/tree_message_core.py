#!/usr/bin/env python3
"""Exact finite checks for the rooted-tree circuit-message system.

This script is a finite verifier, not a proof of the arbitrary-tree theorem.
It generates every unlabeled rooted tree through ``--max-m`` and checks the
proved inequality

    R(T) <= |T| A(T)

For checked sizes 12 and above it also verifies an exact rational sufficient
comparison for the strict Lonely Runner Riesz certificate.
All generating-polynomial coefficients and all evaluations are exact integers
or :class:`fractions.Fraction` objects.

For a compatible circuit-labeling lambda_v in {-1, 0, 1}, put

    delta_v = sum(lambda_c for c a child of v) - lambda_v.

Compatibility means delta_v is also in {-1, 0, 1}.  If X_v and Y_v are the
conditional signed-relation polynomials for lambda_v=0 and lambda_v=+/-1,
respectively, and

    C_s = [z^s] product_c (X_c + Y_c (z + z^-1)),

then

    X_v = C_0 - 2 q C_1,
    Y_v = q^2 (C_0 + C_2) - q C_1.

At the root, its two private base coordinates replace the one private
coordinate of a nonroot circuit, giving

    F_T = C_0 - 2 q C_1 + 2 q^2 C_1 - 2 q^3 (C_0 + C_2).

Finally A(T)=F_T(1/2) and R(T)=-(1/2)F_T'(1/2).
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from functools import lru_cache
from typing import Iterator, TypeAlias


Tree: TypeAlias = tuple["Tree", ...]
Poly: TypeAlias = tuple[int, ...]

ZERO: Poly = (0,)
ONE: Poly = (1,)


def trim(poly: list[int] | tuple[int, ...]) -> Poly:
    """Return a canonical coefficient tuple in increasing degree order."""

    values = list(poly)
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values) if values else ZERO


def poly_add(left: Poly, right: Poly) -> Poly:
    out = [0] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] += value
    for index, value in enumerate(right):
        out[index] += value
    return trim(out)


def poly_scale(poly: Poly, scalar: int) -> Poly:
    return trim([scalar * value for value in poly])


def poly_shift(poly: Poly, degree: int) -> Poly:
    if poly == ZERO:
        return ZERO
    return (0,) * degree + poly


def poly_mul(left: Poly, right: Poly) -> Poly:
    if left == ZERO or right == ZERO:
        return ZERO
    out = [0] * (len(left) + len(right) - 1)
    for left_degree, left_value in enumerate(left):
        for right_degree, right_value in enumerate(right):
            out[left_degree + right_degree] += left_value * right_value
    return trim(out)


def laurent_coefficients(messages: tuple[tuple[Poly, Poly], ...]) -> dict[int, Poly]:
    """Expand product (X + Y(z+z^-1)) as a Laurent polynomial in z."""

    coefficients: dict[int, Poly] = {0: ONE}
    for x_poly, y_poly in messages:
        updated: dict[int, Poly] = {}
        for exponent, coefficient in coefficients.items():
            for step, factor in ((0, x_poly), (-1, y_poly), (1, y_poly)):
                target = exponent + step
                term = poly_mul(coefficient, factor)
                updated[target] = poly_add(updated.get(target, ZERO), term)
        coefficients = updated
    return coefficients


@lru_cache(maxsize=None)
def subtree_message(tree: Tree) -> tuple[Poly, Poly]:
    """Return the exact nonroot messages (X_T, Y_T)."""

    coefficients = laurent_coefficients(tuple(subtree_message(child) for child in tree))

    def coefficient(exponent: int) -> Poly:
        return coefficients.get(exponent, ZERO)

    x_poly = poly_add(coefficient(0), poly_scale(poly_shift(coefficient(1), 1), -2))
    y_poly = poly_add(
        poly_shift(poly_add(coefficient(0), coefficient(2)), 2),
        poly_scale(poly_shift(coefficient(1), 1), -1),
    )
    return x_poly, y_poly


def root_polynomial(tree: Tree) -> Poly:
    """Return F_T(q) for the rooted triangle-circuit tree T."""

    coefficients = laurent_coefficients(tuple(subtree_message(child) for child in tree))

    def coefficient(exponent: int) -> Poly:
        return coefficients.get(exponent, ZERO)

    result = coefficient(0)
    result = poly_add(result, poly_scale(poly_shift(coefficient(1), 1), -2))
    result = poly_add(result, poly_scale(poly_shift(coefficient(1), 2), 2))
    result = poly_add(
        result,
        poly_scale(poly_shift(poly_add(coefficient(0), coefficient(2)), 3), -2),
    )
    return result


def evaluate_at_half(poly: Poly) -> tuple[Fraction, Fraction]:
    """Return (F(1/2), -(1/2)F'(1/2)) exactly."""

    degree = len(poly) - 1
    denominator = 1 << degree
    a_numerator = 0
    r_numerator = 0
    for exponent, coefficient in enumerate(poly):
        scale = 1 << (degree - exponent)
        a_numerator += coefficient * scale
        r_numerator -= exponent * coefficient * scale
    return Fraction(a_numerator, denominator), Fraction(r_numerator, denominator)


def paths(tree: Tree, prefix: tuple[int, ...] = ()) -> Iterator[tuple[int, ...]]:
    """Yield all vertex paths, including the empty path for the root."""

    yield prefix
    for child_index, child in enumerate(tree):
        yield from paths(child, prefix + (child_index,))


def add_leaf(tree: Tree, path: tuple[int, ...]) -> Tree:
    """Attach one leaf at path and recanonicalize the unordered rooted tree."""

    if not path:
        return tuple(sorted(tree + ((),)))
    child_index = path[0]
    children = list(tree)
    children[child_index] = add_leaf(children[child_index], path[1:])
    return tuple(sorted(children))


def next_level(trees: set[Tree]) -> set[Tree]:
    """Generate each unlabeled rooted tree with one additional vertex."""

    result: set[Tree] = set()
    for tree in trees:
        for path in paths(tree):
            result.add(add_leaf(tree, path))
    return result


def graph_polynomial_norms(tree: Tree) -> tuple[int, int]:
    """Return ||Q_T||_2^2 and the sum of its one-factor-deletion norms."""

    vertex_paths = list(paths(tree))
    vertex_index = {path: index + 1 for index, path in enumerate(vertex_paths)}
    edges = [(0, vertex_index[path]) for path in vertex_paths]
    edges.extend(
        (vertex_index[path[:-1]], vertex_index[path]) for path in vertex_paths[1:]
    )
    variable_count = len(vertex_paths) + 1

    def coefficient_norm_squared(excluded_edge: int | None = None) -> int:
        zero_exponent = (0,) * variable_count
        coefficients: dict[tuple[int, ...], int] = {zero_exponent: 1}
        for edge_index, (left, right) in enumerate(edges):
            if edge_index == excluded_edge:
                continue
            updated: dict[tuple[int, ...], int] = {}
            for exponent, coefficient in coefficients.items():
                left_exponent = list(exponent)
                left_exponent[left] += 1
                left_key = tuple(left_exponent)
                updated[left_key] = updated.get(left_key, 0) + coefficient

                right_exponent = list(exponent)
                right_exponent[right] += 1
                right_key = tuple(right_exponent)
                updated[right_key] = updated.get(right_key, 0) - coefficient
            coefficients = {key: value for key, value in updated.items() if value}
        return sum(coefficient * coefficient for coefficient in coefficients.values())

    full_norm = coefficient_norm_squared()
    deletion_sum = sum(coefficient_norm_squared(index) for index in range(len(edges)))
    return full_norm, deletion_sum


def fraction_text(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def verify_level(size: int, trees: set[Tree]) -> dict[str, object]:
    """Run theorem and certificate-threshold checks on one tree level."""

    maximum_ratio_numerator: int | None = None
    maximum_ratio_denominator: int | None = None
    minimum_slack: Fraction | None = None

    for tree in trees:
        a_value, r_value = evaluate_at_half(root_polynomial(tree))
        assert a_value > 0, (size, tree, a_value)

        slack = size * a_value - r_value
        assert slack >= 0, (
            "Rooted-tree theorem regression failed",
            size,
            tree,
            a_value,
            r_value,
            slack,
        )
        if minimum_slack is None or slack < minimum_slack:
            minimum_slack = slack

        ratio_numerator = r_value.numerator * a_value.denominator
        ratio_denominator = r_value.denominator * a_value.numerator
        if maximum_ratio_numerator is None:
            comparison = 1
        else:
            comparison = (
                ratio_numerator * maximum_ratio_denominator
                - maximum_ratio_numerator * ratio_denominator
            )
        if comparison > 0:
            maximum_ratio_numerator = ratio_numerator
            maximum_ratio_denominator = ratio_denominator
    assert maximum_ratio_numerator is not None
    assert maximum_ratio_denominator is not None
    assert minimum_slack is not None

    maximum_ratio = Fraction(maximum_ratio_numerator, maximum_ratio_denominator)
    minimum_certificate = Fraction(1, 1) / (2 * size + 1 + maximum_ratio)
    strict_lrc_certificate = False
    if size in (12, 13):
        # 1-cos(pi/(m+1)) < pi^2/(2(m+1)^2)
        # and pi < 22/7.
        cosine_gap_upper_bound = Fraction(242, 49 * (size + 1) ** 2)
        assert cosine_gap_upper_bound < minimum_certificate
        strict_lrc_certificate = True
    elif size >= 14:
        cosine_gap_upper_bound = Fraction(5, (size + 1) ** 2)
        assert cosine_gap_upper_bound < minimum_certificate
        strict_lrc_certificate = True

    return {
        "m": size,
        "tree_count": len(trees),
        "bound_R_le_mA": True,
        "maximum_R_over_A": fraction_text(maximum_ratio),
        "minimum_A_over_D": fraction_text(minimum_certificate),
        "strict_lrc_riesz_certificate": strict_lrc_certificate,
        "minimum_mA_minus_R": fraction_text(minimum_slack),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--max-m",
        type=int,
        default=12,
        help="largest circuit-tree size to enumerate exactly (1 <= max-m <= 16; default: 12)",
    )
    parser.add_argument(
        "--output",
        type=str,
        help="optional path for the JSON summary",
    )
    args = parser.parse_args()
    if not 1 <= args.max_m <= 16:
        parser.error("--max-m must lie between 1 and 16")
    return args


def main() -> None:
    if not __debug__:
        raise SystemExit("verification requires assertions; do not run with python -O")
    args = parse_args()
    trees: set[Tree] = {()}
    per_size: list[dict[str, object]] = []
    total_trees = 0
    graph_polynomial_identity_checks = 0

    for size in range(1, args.max_m + 1):
        if size > 1:
            trees = next_level(trees)
        result = verify_level(size, trees)
        per_size.append(result)
        total_trees += len(trees)

        if size <= 6:
            for tree in trees:
                augmented = add_leaf(tree, ())
                assert subtree_message(augmented)[0] == root_polynomial(tree)

                norm_squared, deletion_sum = graph_polynomial_norms(tree)
                x_value, u_value = evaluate_at_half(subtree_message(tree)[0])
                factor_count = 2 * size - 1
                assert norm_squared == x_value * (1 << factor_count)
                assert deletion_sum == (factor_count * x_value + u_value) * (
                    1 << (factor_count - 1)
                )
                graph_polynomial_identity_checks += 1

    summary = {
        "status": "PASS",
        "scope": (
            "Finite exact regression verification. The inequality R(T) <= |T| A(T) "
            "is proved symbolically in the manuscript; enumeration supplies only the "
            "two stated finite certificate thresholds."
        ),
        "max_m": args.max_m,
        "total_unlabeled_rooted_trees": total_trees,
        "graph_polynomial_identity_checks_through_s6": graph_polynomial_identity_checks,
        "per_m": per_size,
    }
    encoded = json.dumps(summary, indent=2, sort_keys=True)
    print(encoded)
    if args.output:
        from pathlib import Path

        Path(args.output).write_text(encoded + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
