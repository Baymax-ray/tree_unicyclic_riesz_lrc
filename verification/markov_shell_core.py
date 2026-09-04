#!/usr/bin/env python3
"""Exact transition-shell algebra for odd-cycle words.

The positive-state subclass is not a proved reduction of every odd core.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb

import verify_even_cycle as core


ZERO = core.ZERO


def padd(left, right):
    degree = max(len(left), len(right))
    return tuple(
        core.add(
            left[i] if i < len(left) else ZERO,
            right[i] if i < len(right) else ZERO,
        )
        for i in range(degree)
    )


def pmul(left, right):
    answer = [ZERO for _ in range(len(left) + len(right) - 1)]
    for i, a_value in enumerate(left):
        for j, b_value in enumerate(right):
            answer[i + j] = core.add(
                answer[i + j], core.multiply(a_value, b_value)
            )
    return tuple(answer)


def lifted(matrix):
    """Split a matrix into its diagonal and off-diagonal t-layers."""

    return (
        ((matrix[0][0], Fraction(0)), (Fraction(0), matrix[1][1])),
        ((Fraction(0), matrix[0][1]), (matrix[1][0], Fraction(0))),
    )


def transition_layers(rows):
    """Return total and singly marked even transition-shell slacks."""

    length = len(rows)
    transfers = tuple(lifted(row[0]) for row in rows)
    charges = tuple(lifted(row[1]) for row in rows)
    prefix = [(core.I2,)]
    for transfer in transfers:
        prefix.append(pmul(prefix[-1], transfer))
    suffix = [None] * (length + 1)
    suffix[length] = (core.I2,)
    for i in range(length - 1, -1, -1):
        suffix[i] = pmul(transfers[i], suffix[i + 1])

    marked = []
    total = tuple(ZERO for _ in range(length + 1))
    for i in range(length):
        polynomial = pmul(pmul(prefix[i], charges[i]), suffix[i + 1])
        marked.append(polynomial)
        total = padd(total, polynomial)
    delta = sum((row[2] for row in rows), Fraction(0))
    total_slacks = []
    marked_slacks = []
    for shell in range(length // 2 + 1):
        degree = 2 * shell
        baseline = 2 * comb(length, degree)
        total_slacks.append(core.trace(total[degree]) - baseline * delta)
        marked_slacks.append(
            tuple(
                core.trace(marked[i][degree]) - baseline * rows[i][2]
                for i in range(length)
            )
        )
    return tuple(total_slacks), tuple(marked_slacks)


def positive_state(a_count: int, c_count: int, selected: bool) -> bool:
    """Filter the positive local charge cone; do not reduce excluded states."""

    if (
        not a_count + c_count
        or (selected and not c_count)
        or (a_count, c_count, selected) == (1, 0, False)
    ):
        return False
    _, charge, _ = core.local(a_count, c_count, selected)
    return min(charge[0] + charge[1]) > 0
