#!/usr/bin/env python3
"""Exact local derivative formulas used by the triangle closure verifier.

The exported ``minus_derivative`` function is an independent moment-form
implementation of the derivative entering the sound exact slack ``Q_I``.
Additional audit routines are retained to check the normalization identities
and to document why the proof uses ``Q_I`` rather than a weaker edge master.
"""

from __future__ import annotations

import json
from fractions import Fraction
from itertools import product
from math import comb

from triangle_master import (
    denominator,
    exact_master,
    master_polynomial,
)
from triangle_symbolic import evaluate
from verify_triangle_small_atoms import (
    normalized_atom,
    normalized_quantities,
)
from triangle_conditional import (
    direct_charge,
    local_moments,
)
from triangle_derivative_cone import (
    verify_local_derivative_cone,
    verify_one_selected_residue,
    verify_two_selected_residue,
)


Triple = tuple[int, int, int]


def expected_gamma_plus(minus: Triple, plus: Triple) -> Fraction:
    moments = [local_moments(minus[i], plus[i]) for i in range(3)]
    return sum(
        (
            moments[i][1]
            + moments[(i + 1) % 3][1]
            - 2 * moments[i][0] * moments[(i + 1) % 3][0]
        )
        * (1 + moments[(i + 2) % 3][0])
        for i in range(3)
    )


def minus_derivative(minus: Triple, plus: Triple, index: int) -> Fraction:
    moments = [local_moments(minus[i], plus[i]) for i in range(3)]
    left = (index + 1) % 3
    right = (index + 2) % 3
    mean, second, _ = moments[index]
    left_mean, left_second, _ = moments[left]
    right_mean, right_second, _ = moments[right]
    other_distance = (
        left_second + right_second - 2 * left_mean * right_mean
    )
    return (
        (1 - right_second)
        * (mean - second - left_mean + mean * left_mean)
        + (1 - left_second)
        * (mean - second - right_mean + mean * right_mean)
        - (mean - second) * other_distance
    )


def misnormalized_v(minus: Triple, plus: Triple, mask: Triple) -> Fraction:
    area, _ = normalized_quantities(minus, plus)
    value = (
        2 * sum(minus) + Fraction(sum(plus), 3) - 3
    ) * area + expected_gamma_plus(minus, plus)
    return value + sum(
        direct_charge(minus, plus, i) for i in range(3) if mask[i]
    )


def audit_moment_and_master_identities() -> int:
    checked = 0
    samples = (
        ((0, 1, 8), (0, 0, 0)),
        ((1, 1, 7), (0, 0, 1)),
        ((3, 4, 2), (2, 1, 5)),
        ((9, 0, 0), (1, 4, 0)),
    )
    for minus, plus in samples:
        moments = [local_moments(minus[i], plus[i]) for i in range(3)]
        distances = []
        for i, j, _ in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            distances.append(
                moments[i][1]
                + moments[j][1]
                - 2 * moments[i][0] * moments[j][0]
            )
        area, _ = normalized_quantities(minus, plus)
        assert 2 * area == sum(
            (1 - moments[k][1]) * distances[e]
            for e, k in enumerate((2, 0, 1))
        )
        gamma_plus = sum(
            (1 + moments[k][0]) * distances[e]
            for e, k in enumerate((2, 0, 1))
        )
        gamma_minus = sum(
            (1 - moments[k][0]) * distances[e]
            for e, k in enumerate((2, 0, 1))
        )
        assert gamma_plus == expected_gamma_plus(minus, plus)
        assert gamma_plus + gamma_minus == 2 * sum(distances)

        for unselected_bits in product((0, 1), repeat=3):
            unselected = tuple(i for i, bit in enumerate(unselected_bits) if bit)
            polynomial = master_polynomial(unselected)
            point = minus + plus
            assert evaluate(polynomial, point) == (
                3 * denominator(minus, plus)
                * exact_master(minus, plus, unselected)
            )
            checked += 1

        for index in range(3):
            if not plus[index]:
                continue
            charge_residual = (
                direct_charge(minus, plus, index)
                + (minus[index] + 1) * area
                - minus_derivative(minus, plus, index)
            )
            assert charge_residual >= 0
            if plus[index] == 1:
                assert charge_residual == 0
    return checked


def audit_residual_exhaustion() -> dict[str, object]:
    one = verify_one_selected_residue()
    two = verify_two_selected_residue()
    expected_one_rows = sum(
        (other_minus + 1) * comb(18 - 6 * other_minus + 2, 3)
        for other_minus in range(3)
    )
    expected_two_rows = sum(
        (selected_minus + 1) * comb(26 - 3 * selected_minus, 2)
        for selected_minus in range(9)
    )
    assert expected_one_rows == one["residual_parameter_rows"] == 2036
    assert expected_two_rows == two["residual_parameter_rows"] == 3015
    return {
        "one_selected_rows": expected_one_rows,
        "two_selected_rows": expected_two_rows,
        "one_selected_condition": "6*M_unselected+K<=18",
        "two_selected_condition": "k_unselected=0 and 3*M_selected+K<=26",
    }


def audit_failed_atom_comparison() -> list[dict[str, str]]:
    cases = (
        ((0, 1, 8), (0, 0, 0), (0, 0, 0)),
        ((1, 1, 7), (0, 0, 1), (0, 0, 1)),
    )
    expected = (
        (
            Fraction(469, 2640),
            Fraction(973, 330),
            Fraction(709, 240),
            Fraction(997, 528),
            Fraction(-1, 176),
        ),
        (
            Fraction(25, 176),
            Fraction(1883, 1320),
            Fraction(663, 440),
            Fraction(36, 55),
            Fraction(-53, 660),
        ),
    )
    rows = []
    for (minus, plus, mask), target in zip(cases, expected):
        area, _ = normalized_quantities(minus, plus)
        atom = normalized_atom(minus, plus, mask)
        edge = misnormalized_v(minus, plus, mask)
        unselected = tuple(i for i in range(3) if not mask[i])
        master = exact_master(minus, plus, unselected)
        assert (area, atom, edge, master, atom - edge) == target
        assert atom >= master > 0
        assert atom < edge
        rows.append(
            {
                "minus": str(minus),
                "plus": str(plus),
                "mask": str(mask),
                "area": str(area),
                "actual_atom": str(atom),
                "misnormalized_V_sharp": str(edge),
                "corrected_Stein_master": str(master),
                "actual_minus_V_sharp": str(atom - edge),
            }
        )
    return rows


def audit_failed_analytic_case_bounds() -> list[dict[str, str]]:
    cases = (
        (
            (0, 0, 9), (1, 0, 0), (1, 2),
            Fraction(87, 176), Fraction(993, 176),
            Fraction(145, 12), Fraction(-233, 348),
            "2*M_J+K/3-25/4",
        ),
        (
            (0, 5, 4), (1, 1, 3), (2,),
            Fraction(2297, 4320), Fraction(15029, 6480),
            Fraction(53, 12), Fraction(-503, 9188),
            "M+K/3-25/4",
        ),
        (
            (0, 10, 0), (7, 5, 0), (2,),
            Fraction(1937, 1836), Fraction(28907, 5508),
            Fraction(5), Fraction(-148, 5811),
            "M_selected+K/3-9",
        ),
    )
    rows = []
    for minus, plus, unselected, area_target, master_target, claimed, gap, name in cases:
        area, _ = normalized_quantities(minus, plus)
        master = exact_master(minus, plus, unselected)
        assert (area, master, master / area - claimed) == (
            area_target, master_target, gap
        )
        assert master > 0 and gap < 0
        rows.append({
            "minus": str(minus),
            "plus": str(plus),
            "unselected": str(unselected),
            "corrected_master": str(master),
            "master_over_area": str(master / area),
            "claimed_lower_coefficient": str(claimed),
            "gap": str(gap),
            "disproved_bound": name,
        })
    return rows


def audit_edgewise_generator_obstruction() -> dict[str, str]:
    assert 3 * 3 < 10 and 15 * 15 < 253
    assert Fraction(35, 8) - Fraction(3, 8) * (3 + 15) == Fraction(-19, 8)
    assert Fraction(7, 3) - Fraction(15, 4) == Fraction(-17, 12)
    return {
        "state": "minus=(0,0,9), plus=(1,0,0), selected={0}",
        "first_negative_edge_coefficient": (
            "35/8-3*(sqrt(10)+sqrt(253))/8 < -19/8"
        ),
        "second_negative_edge_coefficient": "7/3-sqrt(253)/4 < -17/12",
        "scope": "obstruction to independent edge-coefficient allocation only",
    }


def main() -> None:
    local = verify_local_derivative_cone()
    identity_checks = audit_moment_and_master_identities()
    exhaustion = audit_residual_exhaustion()
    counterexamples = audit_failed_atom_comparison()
    analytic_counterexamples = audit_failed_analytic_case_bounds()
    edge_obstruction = audit_edgewise_generator_obstruction()
    print(json.dumps({
        "verifier": "triangle_derivative.py",
        "arithmetic": "fractions.Fraction and exact Newton coefficients",
        "local_derivative_cone": local["conclusion"],
        "moment_and_master_checks": identity_checks,
        "residual_exhaustion": exhaustion,
        "failed_misnormalized_atom_comparison": counterexamples,
        "failed_corrected_analytic_case_bounds": analytic_counterexamples,
        "edgewise_generator_obstruction": edge_obstruction,
        "conclusion": (
            "The corrected master is a valid lower bound and the listed "
            "residual rows pass, but the claimed outside-residue inequalities "
            "are false; they do not establish an all-size closure.  The sound "
            "closure instead uses exact Q and is verified separately by "
            "verify_triangle_mixed_closure.py."
        ),
        "status": "PASS_COMPONENTS_CLOSURE_REJECTED",
    }, indent=2))
    print("PASS_COMPONENTS_CLOSURE_REJECTED")


if __name__ == "__main__":
    main()
