#!/usr/bin/env python3
"""Run every proof-facing verifier and compare its output with the paper."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent
CERTIFICATES = ROOT / "certificates"


CHECKS = (
    (
        "tree message cone",
        ["verify_tree_message.py", "--max-m", "13", "--output", "certificates/tree_message_summary.json"],
        ['"status": "PASS"', '"rooted_trees_checked": 20299', '"plus_shell_compensation_checks": 156', '"minus_shell_exceptional_multiplicity_checks": 5'],
    ),
    (
        "tree finite thresholds",
        ["tree_message_core.py", "--max-m", "13", "--output", "certificates/tree_threshold_summary.json"],
        ['"minimum_A_over_D": "305/10331"', '"minimum_A_over_D": "47/1720"'],
    ),
    (
        "unicyclic transfer identities",
        ["verify_unicyclic_transfer.py", "--output", "certificates/unicyclic_transfer_summary.json"],
        ['"status": "PASS"', '"cycle_transfer_A_R_equals_direct_flow": 8', '"rho": "31/7"'],
    ),
    (
        "uniform all-unicyclic bound",
        ["verify_unicyclic_linear.py", "--output", "certificates/unicyclic_linear_summary.json"],
        ['"status": "PASS"', '"first_integer_core_size_certified_by_this_comparison": 27'],
    ),
    (
        "triangle boundary reduction",
        ["verify_triangle_boundary.py", "--output", "certificates/triangle_boundary_summary.json"],
        ['"overall_status": "PASS"', '"canonical_configurations_checked": 9045', '"reduced_canonical_configurations_checked": 2134', '"total_empty_mask_residue_checked": 24', '"minimum_slack": "69/256"'],
    ),
    (
        "triangle small-minus Newton theorem",
        ["verify_triangle_small_atoms.py", "--output", "certificates/triangle_small_atoms_summary.json", "--scan-total", "12"],
        ['"overall_status": "PASS"', '"statement": "T_a(k,j)>=0 for sum(a)=1', '"omitted_mass_ratio_value": "127/48"', '"common_mass": "343/512"'],
    ),
    (
        "triangle mixed closure",
        ["verify_triangle_mixed_closure.py"],
        ["PASS_TRIANGLE_MIXED_CLOSURE", '"states_checked": 250957', '"minimum_Q": "2773/3920"', '"minimum_Q": "31909/33124"', '"minimum_Q": "459/392"'],
    ),
    (
        "triangle mixed closure independent",
        ["verify_triangle_mixed_closure_independent.py"],
        ["PASS_TRIANGLE_MIXED_CLOSURE_INDEPENDENT", '"area_slack_states": 729', '"Q_crosschecks": 3375', '"states_evaluated": 253438', '"labeled_states_covered": 360997', '"closed_count_formula": 107559', '"minimum": "2773/3920"'],
    ),
    (
        "even-cycle all-size certificates",
        ["verify_even_cycle.py"],
        ["local_basis_and_scalar_normalization_checks=120", "newton_certificate_families=73", "newton_nonzero_coefficients=595", "newton_prior_degree_bounds=(3,4)", "PASS_EVEN_CYCLE_SHARP_BOUNDARY"],
    ),
    (
        "odd-frontier exact identities",
        ["verify_odd_frontier.py"],
        ["coefficient_diagonal_telescope_checks=60", "R1_minus_R2=274844/2329965", "PASS_ODD_CYCLE_FRONTIER_IDENTITIES"],
    ),
)


def run_check(name: str, arguments: list[str], expected: list[str]) -> dict[str, object]:
    command = [sys.executable, "-X", "utf8", *arguments]
    print(f"RUN  {name}", flush=True)
    started = time.perf_counter()
    environment = os.environ.copy()
    environment["PYTHONUTF8"] = "1"
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    completed = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        text=True,
        encoding="utf-8",
        errors="strict",
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    elapsed = time.perf_counter() - started
    missing = [token for token in expected if token not in completed.stdout]
    if completed.returncode or missing:
        print(completed.stdout[-12000:], file=sys.stderr)
        raise SystemExit(
            f"FAIL {name}: return code {completed.returncode}; missing markers {missing}"
        )
    slug = re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")
    (CERTIFICATES / f"{slug}.txt").write_text(
        completed.stdout, encoding="utf-8"
    )
    print(f"PASS {name} ({elapsed:.1f} s)", flush=True)
    return {
        "name": name,
        "command": "python -X utf8 " + " ".join(arguments),
        "elapsed_seconds": round(elapsed, 3),
        "expected_markers": expected,
        "status": "PASS",
    }


def main() -> None:
    if not __debug__:
        raise SystemExit("verification requires assertions; do not use python -O")
    CERTIFICATES.mkdir(exist_ok=True)
    started = time.perf_counter()
    rows = [run_check(name, list(args), list(expected)) for name, args, expected in CHECKS]
    report = {
        "status": "PASS",
        "arithmetic": "integers, fractions.Fraction, and exact Q(sqrt(2)); no decisive floating-point checks",
        "python": sys.version.split()[0],
        "checks": rows,
        "total_elapsed_seconds": round(time.perf_counter() - started, 3),
    }
    target = CERTIFICATES / "verification_run_summary.json"
    target.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"PASS_ALL_EXACT_VERIFIERS ({report['total_elapsed_seconds']:.1f} s)")


if __name__ == "__main__":
    main()
