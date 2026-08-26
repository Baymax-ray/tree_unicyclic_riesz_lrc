#!/usr/bin/env python3
"""Exact checks for the special one-coordinate triangle quadratic.

This verifier deliberately studies only the quadratic obtained by fixing the
other two variables in the triangle area kernel W.  It does not replace that
quadratic by an arbitrary polynomial nonnegative on [-1,1].
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isqrt

from verify_triangle_small_atoms import normalized_quantities
from verify_triangle_boundary import fraction_text, weak_compositions


Quadratic = tuple[Fraction, Fraction, Fraction]  # constant, linear, quadratic
Triple = tuple[int, int, int]


@dataclass(frozen=True)
class Surd:
    """An exact number p + q*sqrt(radicand), with rational p and q."""

    rational: Fraction
    radical: Fraction = Fraction(0)
    radicand: int = 1

    def __post_init__(self) -> None:
        object.__setattr__(self, "rational", Fraction(self.rational))
        object.__setattr__(self, "radical", Fraction(self.radical))
        assert self.radicand > 0
        root = isqrt(self.radicand)
        if self.radical and root * root == self.radicand:
            object.__setattr__(
                self, "rational", self.rational + self.radical * root
            )
            object.__setattr__(self, "radical", Fraction(0))
            object.__setattr__(self, "radicand", 1)
        elif not self.radical:
            object.__setattr__(self, "radicand", 1)

    def _coerce_pair(self, other: Surd | Fraction | int) -> tuple[Surd, Surd, int]:
        if not isinstance(other, Surd):
            other = Surd(Fraction(other))
        if self.radical and other.radical:
            assert self.radicand == other.radicand
            return self, other, self.radicand
        radicand = self.radicand if self.radical else other.radicand
        left = Surd(self.rational, self.radical, radicand)
        right = Surd(other.rational, other.radical, radicand)
        return left, right, radicand

    def __add__(self, other: Surd | Fraction | int) -> Surd:
        left, right, radicand = self._coerce_pair(other)
        return Surd(
            left.rational + right.rational,
            left.radical + right.radical,
            radicand,
        )

    __radd__ = __add__

    def __neg__(self) -> Surd:
        return Surd(-self.rational, -self.radical, self.radicand)

    def __sub__(self, other: Surd | Fraction | int) -> Surd:
        return self + (-other if isinstance(other, Surd) else -Fraction(other))

    def __rsub__(self, other: Surd | Fraction | int) -> Surd:
        return -self + other

    def __mul__(self, other: Surd | Fraction | int) -> Surd:
        left, right, radicand = self._coerce_pair(other)
        return Surd(
            left.rational * right.rational
            + left.radical * right.radical * radicand,
            left.rational * right.radical
            + left.radical * right.rational,
            radicand,
        )

    __rmul__ = __mul__

    def __truediv__(self, other: Surd | Fraction | int) -> Surd:
        left, right, radicand = self._coerce_pair(other)
        denominator = (
            right.rational * right.rational
            - right.radical * right.radical * radicand
        )
        assert denominator
        conjugate = Surd(right.rational, -right.radical, radicand)
        numerator = left * conjugate
        return Surd(
            numerator.rational / denominator,
            numerator.radical / denominator,
            radicand,
        )

    def square(self) -> Surd:
        return self * self

    def sign(self) -> int:
        """Return the exact sign without evaluating the square root."""

        p, q, d = self.rational, self.radical, self.radicand
        if not q:
            return (p > 0) - (p < 0)
        if not p:
            return (q > 0) - (q < 0)
        if (p > 0) == (q > 0):
            return 1 if p > 0 else -1
        comparison = p * p - q * q * d
        if not comparison:
            return 0
        if p > 0:
            return 1 if comparison > 0 else -1
        return 1 if comparison < 0 else -1

    def text(self) -> str:
        if not self.radical:
            return fraction_text(self.rational)
        return (
            f"({fraction_text(self.rational)})+"
            f"({fraction_text(self.radical)})*sqrt({self.radicand})"
        )


@dataclass
class LinearRadicals:
    """A rational linear combination of square roots, used only for signs."""

    rational: Fraction
    terms: dict[int, Fraction]

    @classmethod
    def from_surd(cls, value: Surd) -> LinearRadicals:
        terms = {} if not value.radical else {value.radicand: value.radical}
        return cls(value.rational, terms)

    def __add__(self, other: LinearRadicals) -> LinearRadicals:
        terms = dict(self.terms)
        for radicand, coefficient in other.terms.items():
            terms[radicand] = terms.get(radicand, Fraction(0)) + coefficient
            if not terms[radicand]:
                del terms[radicand]
        return LinearRadicals(self.rational + other.rational, terms)

    def bounds(self, decimal_places: int = 40) -> tuple[Fraction, Fraction]:
        scale = 10**decimal_places
        lower = upper = self.rational
        for radicand, coefficient in self.terms.items():
            scaled_floor = isqrt(radicand * scale * scale)
            low_root = Fraction(scaled_floor, scale)
            if scaled_floor * scaled_floor == radicand * scale * scale:
                high_root = low_root
            else:
                high_root = Fraction(scaled_floor + 1, scale)
            if coefficient > 0:
                lower += coefficient * low_root
                upper += coefficient * high_root
            else:
                lower += coefficient * high_root
                upper += coefficient * low_root
        return lower, upper


def q_add(left: Quadratic, right: Quadratic) -> Quadratic:
    return tuple(left[i] + right[i] for i in range(3))  # type: ignore[return-value]


def q_scale(polynomial: Quadratic, scalar: Fraction) -> Quadratic:
    return tuple(scalar * value for value in polynomial)  # type: ignore[return-value]


def q_square(root: Fraction) -> Quadratic:
    return root * root, -2 * root, Fraction(1)


def conditional_w(y: Fraction, z: Fraction) -> Quadratic:
    """Coefficients of W(x,y,z), ascending in x."""

    return (
        y * y + z * z - y * z - y * y * z * z,
        -(y + z) * (1 - y * z),
        1 + y * z - y * y - z * z,
    )


def local_moments(minus: int, plus: int) -> tuple[Fraction, Fraction, Fraction]:
    total = minus + plus + 2
    mean = Fraction(plus - minus - 1, total)
    variance = Fraction(
        (2 * plus + 1) * (2 * minus + 3),
        total * total * (total + 1),
    )
    second = mean * mean + variance
    return mean, second, variance


@dataclass(frozen=True)
class LeafBound:
    mu: Surd
    coefficient: Surd
    center: Surd
    edge_gap: Surd
    mean: Fraction
    second: Fraction
    variance: Fraction


def leaf_bound(minus: int, plus: int) -> LeafBound:
    assert minus >= 0 and plus >= 1
    total = minus + plus + 2
    mean, second, variance = local_moments(minus, plus)
    reciprocal = Fraction(minus + plus + 1, 2 * plus - 1)
    b = 2 * minus * plus + minus - 2 * plus * plus + 5 * plus + 3
    xi = (2 * plus + 1) * (2 * minus + 5) * total
    denominator = (2 * plus - 1) * (2 * plus + 1)
    mu = Surd(Fraction(-b, denominator), Fraction(-1, denominator), xi)
    coefficient = Surd(1 - reciprocal, 0, xi) - mu
    center = Surd(2 * plus + 1, mean, xi) / Surd(2 * plus + 1, 1, xi)
    edge_ratio = Fraction(plus - minus - 2, 2 * plus + 1)
    edge_gap = (Surd(edge_ratio, 0, xi) - mu) * (1 - second)

    # The determinant of the quadratic form N-mu*Q vanishes, and its
    # leading coefficient is positive.  Hence it is exactly one square.
    off_diagonal = Surd(1 - mean - reciprocal, 0, xi) + mu * mean
    constant = Surd(second - mean + 1 - reciprocal, 0, xi) - mu * second
    assert coefficient * constant - off_diagonal.square() == Surd(0)
    assert coefficient.sign() > 0
    assert (coefficient * center + off_diagonal) == Surd(0)
    assert (center + 1).sign() > 0 and (1 - center).sign() > 0

    characteristic_a = 4 * plus * plus - 1
    characteristic_b = 2 * b
    characteristic_c = (
        (minus - plus) ** 2 + 3 * minus - 5 * plus + 1
    )
    assert (
        characteristic_b * characteristic_b
        - 4 * characteristic_a * characteristic_c
        == 4 * xi
    )
    explicit_coefficient = Surd(
        Fraction(2 * plus + 1, denominator),
        Fraction(1, denominator),
        xi,
    )
    assert coefficient == explicit_coefficient
    explicit_edge_gap = Surd(
        Fraction((1 - second) * (2 * minus + 5), denominator),
        Fraction(1 - second, denominator),
        xi,
    )
    assert edge_gap == explicit_edge_gap
    assert edge_gap.sign() > 0
    return LeafBound(
        mu, coefficient, center, edge_gap, mean, second, variance
    )


def polynomial_expectation(polynomial: Quadratic, mean: Fraction, second: Fraction) -> Fraction:
    return polynomial[0] + polynomial[1] * mean + polynomial[2] * second


def selected_functional(
    polynomial: Quadratic, minus: int, plus: int
) -> Fraction:
    """k E[x q(x)/(1+x)] for a quadratic q."""

    mean, second, _ = local_moments(minus, plus)
    reciprocal = Fraction(minus + plus + 1, 2 * plus - 1)
    constant, linear, quadratic = polynomial
    q_at_minus_one = constant - linear + quadratic
    divided_expectation = (
        quadratic * mean + linear - quadratic + q_at_minus_one * reciprocal
    )
    return plus * (
        polynomial_expectation(polynomial, mean, second) - divided_expectation
    )


def conditional_residual(
    bound: LeafBound, plus: int, y: Fraction, z: Fraction
) -> Surd:
    first = (Surd(y) - bound.center).square() * (1 - z * z)
    second = (Surd(z) - bound.center).square() * (1 - y * y)
    edge = bound.edge_gap * (y - z) * (y - z)
    return Fraction(plus, 2) * (bound.coefficient * (first + second) + edge)


def averaged_residual(
    bound: LeafBound,
    plus: int,
    other_left: tuple[Fraction, Fraction, Fraction],
    other_right: tuple[Fraction, Fraction, Fraction],
) -> Surd:
    left_mean, left_second, _ = other_left
    right_mean, right_second, _ = other_right
    left_square = (
        Surd(left_second)
        - 2 * left_mean * bound.center
        + bound.center.square()
    )
    right_square = (
        Surd(right_second)
        - 2 * right_mean * bound.center
        + bound.center.square()
    )
    cross_square = left_second + right_second - 2 * left_mean * right_mean
    return Fraction(plus, 2) * (
        bound.coefficient
        * ((1 - right_second) * left_square + (1 - left_second) * right_square)
        + bound.edge_gap * cross_square
    )


def variance_residual(
    bound: LeafBound,
    plus: int,
    other_left: tuple[Fraction, Fraction, Fraction],
    other_right: tuple[Fraction, Fraction, Fraction],
) -> Surd:
    _, left_second, left_variance = other_left
    _, right_second, right_variance = other_right
    return Fraction(plus, 2) * (
        bound.coefficient
        * (
            (1 - right_second) * left_variance
            + (1 - left_second) * right_variance
        )
        + bound.edge_gap * (left_variance + right_variance)
    )


def direct_charge(minus: Triple, plus: Triple, index: int) -> Fraction:
    area, _ = normalized_quantities(minus, plus)
    previous = list(plus)
    previous[index] -= 1
    previous_area, _ = normalized_quantities(minus, tuple(previous))
    ratio = Fraction(minus[index] + plus[index] + 1, 2 * plus[index] - 1)
    return plus[index] * (area - ratio * previous_area)


def verify_pointwise_identities(grid_denominator: int) -> int:
    checked = 0
    grid = [Fraction(value, grid_denominator) for value in range(-grid_denominator, grid_denominator + 1)]
    for y, z in product(grid, repeat=2):
        polynomial = conditional_w(y, z)
        decomposition = q_add(
            q_add(
                q_scale(q_square(y), Fraction(1 - z * z, 2)),
                q_scale(q_square(z), Fraction(1 - y * y, 2)),
            ),
            q_scale((Fraction(1), Fraction(0), Fraction(-1)), Fraction((y - z) ** 2, 2)),
        )
        assert polynomial == decomposition
        constant, linear, quadratic = polynomial
        assert constant - linear + quadratic == (1 + y) * (1 + z) * (1 - y * z)
        assert constant + linear + quadratic == (1 - y) * (1 - z) * (1 - y * z)
        discriminant = linear * linear - 4 * quadratic * constant
        asserted = -(
            (y - z) ** 2
            * (3 * y * y * z * z + 2 * y * z - 4 * y * y - 4 * z * z + 3)
        )
        assert discriminant == asserted
        if y == z:
            assert polynomial == q_scale(q_square(y), 1 - y * y)
        checked += 1
    return checked


def verify_local_leaf_bounds(max_minus: int, max_plus: int, grid_denominator: int) -> int:
    checked = 0
    grid = [Fraction(value, grid_denominator) for value in range(-grid_denominator, grid_denominator + 1)]
    for minus in range(max_minus + 1):
        for plus in range(1, max_plus + 1):
            bound = leaf_bound(minus, plus)
            for y, z in product(grid, repeat=2):
                polynomial = conditional_w(y, z)
                area = polynomial_expectation(polynomial, bound.mean, bound.second)
                charge = selected_functional(polynomial, minus, plus)
                residual = conditional_residual(bound, plus, y, z)
                asserted = plus * bound.mu * area + residual
                assert asserted == Surd(charge)
                assert residual.sign() >= 0
                checked += 1
    return checked


def bounded_atom_scan(max_total: int) -> dict[str, object]:
    checked = [0, 0, 0, 0]
    variance_certified = [0, 0, 0, 0]
    variance_negative = [0, 0, 0, 0]
    interval_uncertain = [0, 0, 0, 0]
    minimum_atom: tuple[Fraction, Triple, Triple, Triple] | None = None
    zero_orbits: set[tuple[tuple[int, int, int], ...]] = set()
    samples: list[dict[str, object]] = []

    for total in range(max_total + 1):
        for values in weak_compositions(total, 6):
            minus = values[::2]
            plus = values[1::2]
            if not sum(minus):
                continue
            moments = tuple(local_moments(minus[i], plus[i]) for i in range(3))
            area, slack = normalized_quantities(minus, plus)
            for mask in product((0, 1), repeat=3):
                size = sum(mask)
                if not size:
                    continue
                if any(mask[i] and not plus[i] for i in range(3)):
                    continue
                vertices = tuple((minus[i], plus[i], mask[i]) for i in range(3))
                if vertices != tuple(sorted(vertices)):
                    continue

                actual = slack
                lower = LinearRadicals(slack, {})
                for index in range(3):
                    if not mask[index]:
                        continue
                    charge = direct_charge(minus, plus, index)
                    actual += charge
                    bound = leaf_bound(minus[index], plus[index])
                    others = [moments[i] for i in range(3) if i != index]
                    full_residual = averaged_residual(
                        bound, plus[index], others[0], others[1]
                    )
                    predicted = plus[index] * bound.mu * area + full_residual
                    assert predicted == Surd(charge)
                    variance_part = variance_residual(
                        bound, plus[index], others[0], others[1]
                    )
                    assert (full_residual - variance_part).sign() >= 0
                    lower = lower + LinearRadicals.from_surd(
                        plus[index] * bound.mu * area + variance_part
                    )

                assert actual >= 0
                if not actual:
                    zero_orbits.add(vertices)
                item = (actual, minus, plus, mask)
                if minimum_atom is None or item < minimum_atom:
                    minimum_atom = item
                low, high = lower.bounds()
                checked[size] += 1
                if low >= 0:
                    variance_certified[size] += 1
                elif high < 0:
                    variance_negative[size] += 1
                    if len(samples) < 12:
                        samples.append(
                            {
                                "minus": minus,
                                "plus": plus,
                                "mask": mask,
                                "actual_atom": fraction_text(actual),
                                "criterion_sign": "negative by exact rational enclosure",
                                "criterion_upper_bound": fraction_text(high),
                            }
                        )
                else:
                    interval_uncertain[size] += 1

    assert minimum_atom is not None
    assert zero_orbits == {((0, 1, 1), (0, 1, 1), (1, 1, 1))}
    return {
        "max_total": max_total,
        "canonical_atoms_checked_by_mask_size": checked[1:],
        "variance_bound_certified_by_mask_size": variance_certified[1:],
        "variance_criterion_negative_by_mask_size": variance_negative[1:],
        "interval_uncertain_by_mask_size": interval_uncertain[1:],
        "minimum_actual_atom": {
            "value": fraction_text(minimum_atom[0]),
            "minus": minimum_atom[1],
            "plus": minimum_atom[2],
            "mask": minimum_atom[3],
        },
        "zero_orbits": [
            [list(vertex) for vertex in vertices]
            for vertices in sorted(zero_orbits)
        ],
        "negative_criterion_samples": samples,
    }


def verify_uniform_bound_obstruction() -> dict[str, str]:
    minus = (0, 0, 1)
    plus = (0, 0, 1)
    area, slack = normalized_quantities(minus, plus)
    charge = direct_charge(minus, plus, 2)
    bound = leaf_bound(1, 1)
    uniform = Surd(slack) + bound.mu * area
    atom = slack + charge
    assert area == Fraction(7, 16)
    assert slack == Fraction(21, 16)
    assert charge == Fraction(-1, 2)
    assert atom == Fraction(13, 16)
    assert uniform == Surd(Fraction(0), Fraction(-7, 48), 84)
    assert uniform.sign() < 0
    return {
        "state": "a=(0,0,1), k=(0,0,1), mask=001",
        "area": fraction_text(area),
        "plus_minus_slack": fraction_text(slack),
        "selected_charge": fraction_text(charge),
        "actual_atom": fraction_text(atom),
        "sharp_uniform_lower_bound_for_atom": uniform.text(),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid-denominator", type=int, default=6)
    parser.add_argument("--max-minus", type=int, default=8)
    parser.add_argument("--max-plus", type=int, default=8)
    parser.add_argument("--scan-total", type=int, default=14)
    args = parser.parse_args()

    report = {
        "verifier": "triangle_conditional.py",
        "arithmetic": "fractions.Fraction plus exact quadratic-surd signs",
        "pointwise_conditional_states_checked": verify_pointwise_identities(
            args.grid_denominator
        ),
        "pointwise_leaf_bound_states_checked": verify_local_leaf_bounds(
            args.max_minus, args.max_plus, args.grid_denominator
        ),
        "uniform_bound_obstruction": verify_uniform_bound_obstruction(),
        "bounded_atom_scan": bounded_atom_scan(args.scan_total),
        "scope": (
            "The conditional-square and selected-charge lemmas are all-size. "
            "The multi-selected variance criterion is only scanned to the stated total."
        ),
    }
    print(json.dumps(report, indent=2))
    print("PASS: special conditional quadratic and selected-charge identities")


if __name__ == "__main__":
    main()
