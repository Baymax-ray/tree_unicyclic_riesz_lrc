#!/usr/bin/env python3
"""Exact finite audits for the unicyclic structural reductions.

This script is a verifier, not a proof of the proposed all-unicyclic
inequality.  For small graph cores it independently checks four exact links:

1. graph-polynomial coefficient variance = the deleted-factor norm sum;
2. rho = R/A = triangle count - expected open-wedge sum in the Jastrow form;
3. eliminating attached trees and retaining the three cycle Fourier modes
   gives the same (A,R) as direct ternary-flow enumeration; and
4. the balanced-base speed construction has exactly the predicted ternary
   relations, with no collisions among its speeds.

All algebra uses integers or :class:`fractions.Fraction` objects.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Iterable, TypeAlias

import networkx as nx


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from tree_message_core import evaluate_at_half, subtree_message  # noqa: E402


Tree: TypeAlias = tuple["Tree", ...]
PowerPoly: TypeAlias = tuple[Fraction, ...]
Exponent: TypeAlias = tuple[int, ...]
Edge: TypeAlias = tuple[int, int]


def fraction_text(value: Fraction) -> str:
    """Serialize an exact rational in a compact, deterministic form."""

    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def trim(poly: Iterable[Fraction]) -> PowerPoly:
    values = list(poly)
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values) if values else (Fraction(0),)


def poly_add(left: PowerPoly, right: PowerPoly) -> PowerPoly:
    out = [Fraction(0)] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] += value
    for index, value in enumerate(right):
        out[index] += value
    return trim(out)


def poly_scale(poly: PowerPoly, scalar: Fraction) -> PowerPoly:
    return trim(scalar * value for value in poly)


def poly_shift(poly: PowerPoly, degree: int = 1) -> PowerPoly:
    return (Fraction(0),) * degree + poly


def poly_mul(left: PowerPoly, right: PowerPoly) -> PowerPoly:
    out = [Fraction(0)] * (len(left) + len(right) - 1)
    for left_degree, left_value in enumerate(left):
        for right_degree, right_value in enumerate(right):
            out[left_degree + right_degree] += left_value * right_value
    return trim(out)


def fourier_coefficient(poly: PowerPoly, frequency: int) -> Fraction:
    """Return integral p(cos theta)e^(-i k theta) dtheta/(2 pi)."""

    frequency = abs(frequency)
    answer = Fraction(0)
    for degree, coefficient in enumerate(poly):
        if frequency <= degree and (degree - frequency) % 2 == 0:
            choose = (degree - frequency) // 2
            answer += coefficient * Fraction(
                math.comb(degree, choose), 1 << degree
            )
    return answer


def multiply_linear_factor(
    coefficients: dict[Exponent, int], edge: Edge
) -> dict[Exponent, int]:
    left, right = edge
    updated: dict[Exponent, int] = {}
    for exponent, coefficient in coefficients.items():
        left_exponent = list(exponent)
        left_exponent[left] += 1
        left_key = tuple(left_exponent)
        updated[left_key] = updated.get(left_key, 0) + coefficient

        right_exponent = list(exponent)
        right_exponent[right] += 1
        right_key = tuple(right_exponent)
        updated[right_key] = updated.get(right_key, 0) - coefficient
    return {key: value for key, value in updated.items() if value}


def graph_polynomial_coefficients(
    vertex_count: int, edges: list[Edge], excluded_edge: int | None = None
) -> dict[Exponent, int]:
    coefficients = {(0,) * vertex_count: 1}
    for edge_index, edge in enumerate(edges):
        if edge_index != excluded_edge:
            coefficients = multiply_linear_factor(coefficients, edge)
    return coefficients


def norm_squared(coefficients: dict[Exponent, int]) -> int:
    return sum(value * value for value in coefficients.values())


def cone_edges(core: nx.Graph) -> list[Edge]:
    size = core.number_of_nodes()
    edges = [(0, vertex + 1) for vertex in range(size)]
    edges.extend((left + 1, right + 1) for left, right in sorted(core.edges()))
    return edges


def coefficient_audit(core: nx.Graph) -> dict[str, Fraction | int]:
    edges = cone_edges(core)
    vertex_count = core.number_of_nodes() + 1
    coefficients = graph_polynomial_coefficients(vertex_count, edges)
    full_norm = norm_squared(coefficients)
    deletion_sum = sum(
        norm_squared(graph_polynomial_coefficients(vertex_count, edges, index))
        for index in range(len(edges))
    )

    degrees = [0] * vertex_count
    for left, right in edges:
        degrees[left] += 1
        degrees[right] += 1

    means = []
    centered_second_moment = Fraction(0)
    for vertex, degree in enumerate(degrees):
        first = sum(
            coefficient * coefficient * exponent[vertex]
            for exponent, coefficient in coefficients.items()
        )
        mean = Fraction(first, full_norm)
        assert mean == Fraction(degree, 2)
        means.append(mean)
        centered_second_moment += Fraction(
            sum(
                coefficient
                * coefficient
                * (2 * exponent[vertex] - degree) ** 2
                for exponent, coefficient in coefficients.items()
            ),
            4 * full_norm,
        )

    deletion_ratio = Fraction(deletion_sum, full_norm)
    assert centered_second_moment == deletion_ratio
    factor_count = len(edges)
    rho = 2 * deletion_ratio - factor_count
    return {
        "factor_count": factor_count,
        "full_norm_squared": full_norm,
        "deletion_norm_sum": deletion_sum,
        "total_exponent_variance": centered_second_moment,
        "rho": rho,
    }


def constant_term_integral(
    vertex_count: int,
    edges: list[Edge],
    sine_edges: frozenset[int] = frozenset(),
) -> Fraction:
    """Integrate products of f=1-cos and J=i sin edge factors exactly."""

    coefficients: dict[Exponent, Fraction] = {
        (0,) * vertex_count: Fraction(1)
    }
    for edge_index, (left, right) in enumerate(edges):
        if edge_index in sine_edges:
            # J(theta_left-theta_right)=i sin(theta_left-theta_right).
            modes = {1: Fraction(1, 2), -1: Fraction(-1, 2)}
        else:
            modes = {0: Fraction(1), 1: Fraction(-1, 2), -1: Fraction(-1, 2)}
        updated: dict[Exponent, Fraction] = {}
        for exponent, coefficient in coefficients.items():
            for mode, factor in modes.items():
                target = list(exponent)
                target[left] += mode
                target[right] -= mode
                key = tuple(target)
                updated[key] = updated.get(key, Fraction(0)) + coefficient * factor
        coefficients = {key: value for key, value in updated.items() if value}
    return coefficients.get((0,) * vertex_count, Fraction(0))


def wedge_expectation(
    vertex_count: int,
    edges: list[Edge],
    edge_index: dict[frozenset[int], int],
    partition: Fraction,
    center: int,
    left: int,
    right: int,
) -> Fraction:
    """Return one oriented cotangent-wedge expectation exactly."""

    first_index = edge_index[frozenset((center, left))]
    second_index = edge_index[frozenset((center, right))]
    first_edge = edges[first_index]
    second_edge = edges[second_index]
    first_sign = 1 if first_edge[0] == center else -1
    second_sign = 1 if second_edge[0] == center else -1
    # Each stored J is i*sin in the stored orientation, hence
    # sin(center-left)sin(center-right)=-sign_1 sign_2 J_1 J_2.
    numerator = (
        -first_sign
        * second_sign
        * constant_term_integral(
            vertex_count,
            edges,
            frozenset((first_index, second_index)),
        )
    )
    return numerator / partition


def wedge_audit(core: nx.Graph, rho: Fraction) -> dict[str, Fraction | int]:
    edges = cone_edges(core)
    vertex_count = core.number_of_nodes() + 1
    graph = nx.Graph()
    graph.add_nodes_from(range(vertex_count))
    graph.add_edges_from(edges)
    edge_index = {frozenset(edge): index for index, edge in enumerate(edges)}
    partition = constant_term_integral(vertex_count, edges)
    assert partition > 0

    closed_sum = Fraction(0)
    open_sum = Fraction(0)
    closed_wedges = 0
    open_wedges = 0
    for center in graph.nodes():
        neighbors = sorted(graph.neighbors(center))
        for left, right in itertools.combinations(neighbors, 2):
            expectation = wedge_expectation(
                vertex_count,
                edges,
                edge_index,
                partition,
                center,
                left,
                right,
            )
            if graph.has_edge(left, right):
                closed_sum += expectation
                closed_wedges += 1
            else:
                open_sum += expectation
                open_wedges += 1

    triangle_count = sum(nx.triangles(graph).values()) // 3
    assert closed_wedges == 3 * triangle_count
    assert closed_sum == -triangle_count
    assert rho == triangle_count - open_sum
    return {
        "triangle_count": triangle_count,
        "closed_wedge_count": closed_wedges,
        "open_wedge_count": open_wedges,
        "closed_wedge_expectation_sum": closed_sum,
        "open_wedge_expectation_sum": open_sum,
    }


def flow_polynomial(core: nx.Graph) -> tuple[tuple[int, ...], Counter[int]]:
    edges = sorted(core.edges())
    size = core.number_of_nodes()
    histogram: Counter[int] = Counter()
    for labels in itertools.product((-1, 0, 1), repeat=len(edges)):
        divergence = [0] * size
        for label, (left, right) in zip(labels, edges):
            divergence[left] -= label
            divergence[right] += label
        if all(abs(value) <= 1 for value in divergence):
            support = sum(value != 0 for value in labels) + sum(
                value != 0 for value in divergence
            )
            histogram[support] += 1
    maximum = max(histogram, default=0)
    coefficients = tuple(
        ((-1) ** degree) * histogram.get(degree, 0)
        for degree in range(maximum + 1)
    )
    return coefficients, histogram


def rooted_component(
    graph: nx.Graph, vertex: int, parent: int, cycle_vertices: set[int]
) -> Tree:
    children = [
        rooted_component(graph, child, vertex, cycle_vertices)
        for child in graph.neighbors(vertex)
        if child != parent and child not in cycle_vertices
    ]
    return tuple(sorted(children))


def matrix_multiply(
    left: list[list[Fraction]], right: list[list[Fraction]]
) -> list[list[Fraction]]:
    size = len(left)
    return [
        [
            sum((left[row][mid] * right[mid][column] for mid in range(size)), Fraction(0))
            for column in range(size)
        ]
        for row in range(size)
    ]


def matrix_trace(matrix: list[list[Fraction]]) -> Fraction:
    return sum((matrix[index][index] for index in range(len(matrix))), Fraction(0))


def transfer_audit(core: nx.Graph) -> dict[str, Fraction | int]:
    cycles = nx.cycle_basis(core)
    assert len(cycles) == 1
    cycle = cycles[0]
    cycle_set = set(cycle)
    # Put the unique cycle in adjacency order; cycle_basis already supplies
    # such an order, but this assertion prevents a silent convention drift.
    assert all(core.has_edge(cycle[index], cycle[(index + 1) % len(cycle)]) for index in range(len(cycle)))

    effective: list[tuple[PowerPoly, PowerPoly]] = []
    branch_vertices = 0
    for cycle_vertex in cycle:
        branches = [
            rooted_component(core, child, cycle_vertex, cycle_set)
            for child in core.neighbors(cycle_vertex)
            if child not in cycle_set
        ]
        branch_vertices += sum(tree_size(branch) for branch in branches)
        product_h: PowerPoly = (Fraction(1),)
        product_r: PowerPoly = (Fraction(0),)
        for branch in branches:
            x_poly, y_poly = subtree_message(branch)
            x_value, x_r = evaluate_at_half(x_poly)
            y_value, y_r = evaluate_at_half(y_poly)
            h = (x_value, 2 * y_value)
            r = (x_r, 2 * y_r)
            product_r = poly_add(
                poly_mul(product_r, h), poly_mul(product_h, r)
            )
            product_h = poly_mul(product_h, h)

        g = poly_add(product_h, poly_scale(poly_shift(product_h), Fraction(-1)))
        sigma = poly_add(
            poly_shift(product_h),
            poly_add(product_r, poly_scale(poly_shift(product_r), Fraction(-1))),
        )
        effective.append((g, sigma))

    assert branch_vertices + len(cycle) == core.number_of_nodes()
    modes = (-1, 0, 1)
    edge_fourier = {-1: Fraction(-1, 2), 0: Fraction(1), 1: Fraction(-1, 2)}
    edge_radial = {-1: Fraction(1, 2), 0: Fraction(0), 1: Fraction(1, 2)}
    matrices: list[list[list[Fraction]]] = []
    radial_matrices: list[list[list[Fraction]]] = []
    for g, sigma in effective:
        gamma = {frequency: fourier_coefficient(g, frequency) for frequency in range(-2, 3)}
        tau = {frequency: fourier_coefficient(sigma, frequency) for frequency in range(-2, 3)}
        matrices.append(
            [
                [edge_fourier[right] * gamma[right - left] for right in modes]
                for left in modes
            ]
        )
        radial_matrices.append(
            [
                [
                    edge_radial[right] * gamma[right - left]
                    + edge_fourier[right] * tau[right - left]
                    for right in modes
                ]
                for left in modes
            ]
        )

    identity = [
        [Fraction(int(row == column)) for column in range(3)] for row in range(3)
    ]
    product = identity
    for matrix in matrices:
        product = matrix_multiply(product, matrix)
    transfer_a = matrix_trace(product)

    transfer_r = Fraction(0)
    for marked in range(len(matrices)):
        product = identity
        for index, matrix in enumerate(matrices):
            product = matrix_multiply(
                product, radial_matrices[index] if index == marked else matrix
            )
        transfer_r += matrix_trace(product)

    flow, _ = flow_polynomial(core)
    direct_a, direct_r = evaluate_at_half(flow)
    assert transfer_a == direct_a
    assert transfer_r == direct_r
    return {
        "cycle_length": len(cycle),
        "transfer_A": transfer_a,
        "transfer_R": transfer_r,
    }


def worked_triangle_leaf_example() -> dict[str, object]:
    core = nx.Graph([(0, 1), (0, 2), (0, 3), (1, 2)])
    speeds = sorted([8**i for i in range(4)] + [abs(8**i - 8**j) for i, j in core.edges()])
    assert speeds == [1, 7, 8, 56, 63, 64, 511, 512]
    flow, histogram = flow_polynomial(core)
    assert flow == (1, 0, 0, -10, 10, -4, 8, -6)
    speed_histogram = Counter()
    for signs in itertools.product((-1, 0, 1), repeat=len(speeds)):
        if sum(sign * speed for sign, speed in zip(signs, speeds)) == 0:
            speed_histogram[sum(sign != 0 for sign in signs)] += 1
    assert speed_histogram == histogram
    transfer = transfer_audit(core)
    assert transfer["transfer_A"] == Fraction(21, 64)
    assert transfer["transfer_R"] == Fraction(93, 64)
    gamma = tuple(fourier_coefficient((Fraction(1), Fraction(-1, 2), Fraction(-1, 2)), j) for j in range(3))
    assert gamma == (Fraction(3, 4), Fraction(-1, 4), Fraction(-1, 8))
    return {
        "speeds": speeds, "X_H_coefficients": flow,
        "signed_relations": sum(histogram.values()),
        "A": "21/64", "R": "93/64", "rho": "31/7",
    }


def tree_size(tree: Tree) -> int:
    return 1 + sum(tree_size(child) for child in tree)


def balanced_base_audit(core: nx.Graph) -> dict[str, int]:
    size = core.number_of_nodes()
    edges = sorted(core.edges())
    base = max(7, size + 2)
    vertex_speeds = [base**index for index in range(size)]
    edge_speeds = [
        abs(vertex_speeds[right] - vertex_speeds[left]) for left, right in edges
    ]
    speeds = vertex_speeds + edge_speeds
    assert len(set(speeds)) == len(speeds)
    assert all(speed > 0 for speed in speeds)

    _, predicted_histogram = flow_polynomial(core)
    observed_histogram: Counter[int] = Counter()
    relation_count = 0
    for vertex_labels in itertools.product((-1, 0, 1), repeat=size):
        for edge_labels in itertools.product((-1, 0, 1), repeat=len(edges)):
            total = sum(
                coefficient * speed
                for coefficient, speed in zip(vertex_labels, vertex_speeds)
            ) + sum(
                coefficient * speed
                for coefficient, speed in zip(edge_labels, edge_speeds)
            )
            if total != 0:
                continue
            divergence = [0] * size
            for label, (left, right) in zip(edge_labels, edges):
                divergence[left] -= label
                divergence[right] += label
            assert tuple(vertex_labels) == tuple(-value for value in divergence)
            support = sum(value != 0 for value in vertex_labels) + sum(
                value != 0 for value in edge_labels
            )
            observed_histogram[support] += 1
            relation_count += 1
    assert observed_histogram == predicted_histogram
    return {
        "base": base,
        "speed_count": len(speeds),
        "relation_count": relation_count,
    }


def obstruction_regression_audit() -> dict[str, object]:
    """Lock in exact counterexamples to three tempting local invariants."""

    old_core = nx.star_graph(5)
    extended_core = old_core.copy()
    extended_core.add_edge(1, 6)
    old = coefficient_audit(old_core)
    extended = coefficient_audit(extended_core)
    rho_increment = extended["rho"] - old["rho"]
    variance_increment = (
        extended["total_exponent_variance"]
        - old["total_exponent_variance"]
    )
    assert old["rho"] == Fraction(205, 109)
    assert extended["rho"] == Fraction(460, 159)
    assert rho_increment == Fraction(17545, 17331)
    assert old["total_exponent_variance"] == Fraction(702, 109)
    assert extended["total_exponent_variance"] == Fraction(2527, 318)
    assert variance_increment == Fraction(3, 2) + Fraction(107, 17331)
    assert variance_increment > Fraction(3, 2)

    def nonedge_group(core: nx.Graph, left: int, right: int) -> Fraction:
        edges = cone_edges(core)
        vertex_count = core.number_of_nodes() + 1
        edge_index = {frozenset(edge): index for index, edge in enumerate(edges)}
        partition = constant_term_integral(vertex_count, edges)
        # The cone vertex is 0; core vertex v is shifted to v+1.
        answer = wedge_expectation(
            vertex_count,
            edges,
            edge_index,
            partition,
            0,
            left + 1,
            right + 1,
        )
        for center in nx.common_neighbors(core, left, right):
            answer += wedge_expectation(
                vertex_count,
                edges,
                edge_index,
                partition,
                center + 1,
                left + 1,
                right + 1,
            )
        return answer

    triangle_tail = nx.Graph(
        ((0, 1), (1, 2), (2, 0), (0, 3), (3, 4))
    )
    triangle_tail_group = nonedge_group(triangle_tail, 4, 1)
    assert not triangle_tail.has_edge(4, 1)
    assert list(nx.common_neighbors(triangle_tail, 4, 1)) == []
    assert triangle_tail_group == Fraction(-1, 11)

    square_leaf = nx.Graph(
        ((0, 1), (1, 2), (2, 3), (3, 0), (0, 4))
    )
    square_leaf_group = nonedge_group(square_leaf, 4, 2)
    assert not square_leaf.has_edge(4, 2)
    assert list(nx.common_neighbors(square_leaf, 4, 2)) == []
    assert square_leaf_group == Fraction(-1, 4)

    return {
        "simplicial_leaf_extension": {
            "old_rho": fraction_text(old["rho"]),
            "extended_rho": fraction_text(extended["rho"]),
            "rho_increment": fraction_text(rho_increment),
            "old_total_exponent_variance": fraction_text(
                old["total_exponent_variance"]
            ),
            "extended_total_exponent_variance": fraction_text(
                extended["total_exponent_variance"]
            ),
            "total_exponent_variance_increment": fraction_text(
                variance_increment
            ),
            "excess_over_three_halves": fraction_text(
                variance_increment - Fraction(3, 2)
            ),
            "correction": "The exact excess is 107/17331, not 107/34662.",
        },
        "negative_nonedge_groups": {
            "triangle_with_length_two_tail": fraction_text(triangle_tail_group),
            "four_cycle_with_one_leaf": fraction_text(square_leaf_group),
        },
    }


def triangle_three_boundary_audit() -> dict[str, object]:
    """Audit the endpoint reduction for one tree message per C3 vertex."""

    core = nx.cycle_graph(3)
    edges = cone_edges(core)
    vertex_count = 4
    edge_modes = {
        0: Fraction(1),
        1: Fraction(-1, 2),
        -1: Fraction(-1, 2),
    }
    radial_modes = {1: Fraction(1, 2), -1: Fraction(1, 2)}

    def affine_modes(poly: tuple[Fraction, Fraction]) -> dict[int, Fraction]:
        constant, slope = poly
        return {0: constant, 1: slope / 2, -1: slope / 2}

    def weighted_integral(
        weights: tuple[tuple[Fraction, Fraction], ...],
        radial_edge: int | None = None,
    ) -> Fraction:
        coefficients: dict[Exponent, Fraction] = {
            (0,) * vertex_count: Fraction(1)
        }
        for edge_index, (left, right) in enumerate(edges):
            modes = radial_modes if edge_index == radial_edge else edge_modes
            updated: dict[Exponent, Fraction] = {}
            for exponent, coefficient in coefficients.items():
                for mode, factor in modes.items():
                    target = list(exponent)
                    target[left] += mode
                    target[right] -= mode
                    key = tuple(target)
                    updated[key] = updated.get(key, Fraction(0)) + coefficient * factor
            coefficients = {key: value for key, value in updated.items() if value}

        # Core vertices 0,1,2 become cone vertices 1,2,3.
        for vertex, weight in enumerate(weights, start=1):
            updated = {}
            for exponent, coefficient in coefficients.items():
                for mode, factor in affine_modes(weight).items():
                    target = list(exponent)
                    target[vertex] += mode
                    target[0] -= mode
                    key = tuple(target)
                    updated[key] = updated.get(key, Fraction(0)) + coefficient * factor
            coefficients = {key: value for key, value in updated.items() if value}
        return coefficients.get((0,) * vertex_count, Fraction(0))

    # Each state is (t, eta(-1), eta(1), label).  For a nonleaf message
    # h=1+t*x, endpoint monotonicity permits the least residuals below.
    absent = (Fraction(0), Fraction(0), Fraction(0), "A")
    leaf = (Fraction(1, 2), Fraction(-1, 2), Fraction(3, 2), "L")
    nonleaf = tuple(
        (
            slope,
            max(Fraction(0), 1 - 3 * slope),
            1 + slope,
            "N",
        )
        for slope in (Fraction(-1), Fraction(1, 3), Fraction(1))
    )

    def formula(states) -> Fraction:
        slopes = [state[0] for state in states]
        eta_minus = [state[1] for state in states]
        eta_plus = [state[2] for state in states]
        answer = 24 * sum(slopes)
        answer -= 22 * sum(
            slopes[left] * slopes[right]
            for left, right in itertools.combinations(range(3), 2)
        )
        answer -= 3 * slopes[0] * slopes[1] * slopes[2]
        for index in range(3):
            other = [item for item in range(3) if item != index]
            left, right = slopes[other[0]], slopes[other[1]]
            minus_coefficient = 60 - 10 * (left + right) - 5 * left * right
            plus_coefficient = 36 - 14 * (left + right) + left * right
            assert minus_coefficient > 0 and plus_coefficient > 0
            answer += (
                eta_minus[index] * minus_coefficient
                + eta_plus[index] * plus_coefficient
            ) / 2
        return answer

    def direct_slack(states) -> Fraction:
        h = tuple((Fraction(1), state[0]) for state in states)
        eta = tuple(
            (
                (state[1] + state[2]) / 2,
                (state[2] - state[1]) / 2,
            )
            for state in states
        )
        derivative = tuple((state[0], state[0]) for state in states)
        a_value = weighted_integral(h)
        base_radial = sum(
            (weighted_integral(h, radial_edge=edge) for edge in range(len(edges))),
            Fraction(0),
        )
        residual = Fraction(0)
        derivative_term = Fraction(0)
        for index in range(3):
            residual_weights = list(h)
            residual_weights[index] = eta[index]
            residual += weighted_integral(tuple(residual_weights))

            derivative_weights = list(h)
            derivative_weights[index] = derivative[index]
            derivative_term += weighted_integral(tuple(derivative_weights))
        return 4 * a_value - base_radial + residual + derivative_term

    expected_minima = {
        "AAA": Fraction(0),
        "AAL": Fraction(24),
        "AAN": Fraction(32),
        "ALL": Fraction(69, 2),
        "ALN": Fraction(45),
        "ANN": Fraction(166, 3),
        "LLL": Fraction(261, 8),
        "LLN": Fraction(44),
        "LNN": Fraction(87, 2),
        "NNN": Fraction(30),
    }
    observed_minima: dict[str, Fraction] = {}
    endpoint_checks = 0
    for absent_count in range(4):
        for leaf_count in range(4 - absent_count):
            nonleaf_count = 3 - absent_count - leaf_count
            category = "A" * absent_count + "L" * leaf_count + "N" * nonleaf_count
            minimum: Fraction | None = None
            for nonleaf_states in itertools.product(nonleaf, repeat=nonleaf_count):
                states = (absent,) * absent_count + (leaf,) * leaf_count + nonleaf_states
                exact_formula = formula(states)
                exact_direct = 128 * direct_slack(states)
                assert exact_formula == exact_direct, (
                    category,
                    states,
                    exact_formula,
                    exact_direct,
                )
                assert exact_formula >= 0
                minimum = exact_formula if minimum is None else min(minimum, exact_formula)
                endpoint_checks += 1
            assert minimum is not None
            observed_minima[category] = minimum
    assert observed_minima == expected_minima
    return {
        "endpoint_checks": endpoint_checks,
        "minimum_128_times_slack_by_category": {
            category: fraction_text(value)
            for category, value in sorted(observed_minima.items())
        },
    }


def canonical_graphs(predicate) -> list[nx.Graph]:
    graphs = []
    for graph in nx.graph_atlas_g():
        if predicate(graph):
            graphs.append(nx.convert_node_labels_to_integers(graph))
    return graphs


def run() -> dict[str, object]:
    unicyclic = canonical_graphs(
        lambda graph: 3 <= len(graph) <= 5
        and nx.is_connected(graph)
        and graph.number_of_edges() == len(graph)
    )
    small_cores = canonical_graphs(lambda graph: 1 <= len(graph) <= 4)

    minimum_open: Fraction | None = None
    maximum_rho: Fraction | None = None
    cycle_length_counts: Counter[int] = Counter()
    for core in unicyclic:
        coefficient = coefficient_audit(core)
        wedge = wedge_audit(core, coefficient["rho"])
        transfer = transfer_audit(core)
        core_triangle_count = sum(nx.triangles(core).values()) // 3
        expected_triangles = core.number_of_edges() + core_triangle_count
        assert wedge["triangle_count"] == expected_triangles
        assert core_triangle_count == int(transfer["cycle_length"] == 3)
        cycle_length_counts[transfer["cycle_length"]] += 1
        open_sum = wedge["open_wedge_expectation_sum"]
        rho = coefficient["rho"]
        minimum_open = open_sum if minimum_open is None else min(minimum_open, open_sum)
        maximum_rho = rho if maximum_rho is None else max(maximum_rho, rho)

    total_relations = 0
    maximum_speed_count = 0
    for core in small_cores:
        realization = balanced_base_audit(core)
        total_relations += realization["relation_count"]
        maximum_speed_count = max(maximum_speed_count, realization["speed_count"])

    triangle_boundary = triangle_three_boundary_audit()
    obstruction_regressions = obstruction_regression_audit()

    assert minimum_open is not None and maximum_rho is not None
    return {
        "status": "PASS",
        "scope": {
            "unlabeled_connected_unicyclic_cores_through_vertices": 5,
            "unicyclic_core_count": len(unicyclic),
            "all_unlabeled_simple_cores_through_vertices": 4,
            "balanced_base_core_count": len(small_cores),
        },
        "checks": {
            "coefficient_variance_equals_deletion_ratio": len(unicyclic),
            "rho_equals_triangle_count_minus_open_wedges": len(unicyclic),
            "closed_triangle_wedge_identity": len(unicyclic),
            "cycle_transfer_A_R_equals_direct_flow": len(unicyclic),
            "balanced_base_distinctness_and_complete_ternary_histogram": len(small_cores),
            "triangle_three_boundary_endpoint_formula": triangle_boundary[
                "endpoint_checks"
            ],
            "failed_local_invariant_regressions": 3,
        },
        "unicyclic_summary": {
            "cycle_length_counts": {
                str(length): count for length, count in sorted(cycle_length_counts.items())
            },
            "minimum_open_wedge_expectation_sum": fraction_text(minimum_open),
            "maximum_rho": fraction_text(maximum_rho),
        },
        "balanced_base_summary": {
            "maximum_speed_count": maximum_speed_count,
            "total_exact_relations_across_checked_cores": total_relations,
        },
        "triangle_three_boundary_summary": triangle_boundary,
        "worked_triangle_leaf_example": worked_triangle_leaf_example(),
        "obstruction_regression_summary": obstruction_regressions,
        "limitations": [
            "Finite exact checks do not prove open-wedge positivity for arbitrary unicyclic cores.",
            "The balanced-base audit is exhaustive only for the reported small-core range.",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output",
        type=Path,
        default=SCRIPT_DIR / "unicyclic_transfer_summary.json",
    )
    args = parser.parse_args()
    result = run()
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
