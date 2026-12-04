#!/usr/bin/env python3
"""Run all article figure scripts.

This script discovers every Python file in ``examples/article_figures`` and
executes them in sorted order from the repository root, each in its own
process. Every script writes into one output folder (``--output-dir``, default
``~/vlab4mic_outputs/article_figures``), passed to the scripts and to VLab4Mic
through the ``VLAB4MIC_OUTPUT_DIR`` environment variable. Output names start
with the figure and panel they belong to (e.g. ``ed_fig2b_...``).

Scripts that read the outputs of other scripts run after them:
``ed_fig1_clathrin_blur_linkage.py`` after ``fig2_distinguishability.py`` (it
is given the newest ``<date>fig2_distinguishability.csv``) and
``ed_fig3abc_quantifications.py`` after the five Extended Data Fig. 3 method
scripts. The number of worker processes of the scripts that run in parallel
is set with ``--workers`` (``VLAB4MIC_N_WORKERS``, default 2); each worker can
need about 4 GB of memory.

Examples::

    python generate_figures.py --dry-run
    python generate_figures.py --output-dir ~/article_figures --keep-going
    python generate_figures.py --pattern "ed_fig3*"
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent
FIGURE_SCRIPTS_DIR = REPO_ROOT / "examples" / "article_figures"
DEFAULT_OUTPUT_DIR = Path.home() / "vlab4mic_outputs" / "article_figures"
# scripts that read the outputs of other scripts, run after all the others
RUN_LAST = ("ed_fig1_clathrin_blur_linkage.py", "ed_fig3abc_quantifications.py")
# environment settings that reproduce the article for individual scripts
SCRIPT_ENV = {
    "si_table6_probe_geometry.py": {"VLAB4MIC_N_REALISATIONS": "10"},  # 10 pores
}


def discover_scripts(pattern: str = "*.py") -> list[Path]:
    """Return the article figure scripts in run order: sorted by name, with
    the scripts in RUN_LAST after the others."""
    return sorted(FIGURE_SCRIPTS_DIR.glob(pattern), key=lambda p: (p.name in RUN_LAST, p.name))


def script_args(script: Path, output_dir: Path) -> list[str] | None:
    """Command-line arguments of a script; None if its input is missing.

    ed_fig1_clathrin_blur_linkage.py reads the newest
    <date>fig2_distinguishability.csv written by fig2_distinguishability.py.
    """
    if script.name == "ed_fig1_clathrin_blur_linkage.py":
        tables = sorted(output_dir.glob("*fig2_distinguishability.csv"))
        return [str(tables[-1])] if tables else None
    return []


def run_script(script: Path, *, env: dict[str, str], args: list[str] = ()) -> int:
    """Run one figure script and return its process exit code."""
    relative_script = script.relative_to(REPO_ROOT)
    print(f"\n=== Running {relative_script} ===", flush=True)
    completed = subprocess.run(
        [sys.executable, str(relative_script), *args],
        cwd=REPO_ROOT,
        env=env,
        check=False,
    )
    if completed.returncode == 0:
        print(f"=== Finished {relative_script} ===", flush=True)
    else:
        print(
            f"=== Failed {relative_script} with exit code {completed.returncode} ===",
            flush=True,
        )
    return completed.returncode


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run all scripts in examples/article_figures."
    )
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="Continue running remaining scripts after a script fails.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print the scripts that would run without executing them.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Folder for every output (default: {DEFAULT_OUTPUT_DIR}).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help="Worker processes for the scripts that run in parallel "
        "(VLAB4MIC_N_WORKERS; default: its current value, or 2).",
    )
    parser.add_argument(
        "--pattern",
        default="*.py",
        help="Glob pattern to select scripts inside examples/article_figures.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    scripts = discover_scripts(args.pattern)

    if not FIGURE_SCRIPTS_DIR.is_dir():
        print(f"Figure script directory not found: {FIGURE_SCRIPTS_DIR}", file=sys.stderr)
        return 2
    if not scripts:
        print(f"No scripts found in {FIGURE_SCRIPTS_DIR} matching {args.pattern}")
        return 0

    output_dir = args.output_dir.expanduser().resolve()
    print(f"Output folder: {output_dir}")
    print("Article figure scripts:")
    for script in scripts:
        print(f" - {script.relative_to(REPO_ROOT)}")

    if args.dry_run:
        return 0

    output_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.setdefault("MPLBACKEND", "Agg")
    env["VLAB4MIC_OUTPUT_DIR"] = str(output_dir)
    if args.workers is not None:
        env["VLAB4MIC_N_WORKERS"] = str(args.workers)
    else:
        env.setdefault("VLAB4MIC_N_WORKERS", "2")
    failures: list[tuple[Path, int]] = []
    passed = 0
    ran = 0

    for script in scripts:
        ran += 1
        extra = script_args(script, output_dir)
        if extra is None:
            print(f"\n=== Skipped {script.relative_to(REPO_ROOT)}: its input from another script is missing ===")
            returncode = 1
        else:
            returncode = run_script(script, env={**env, **SCRIPT_ENV.get(script.name, {})}, args=extra)
        if returncode != 0:
            failures.append((script, returncode))
            if not args.keep_going:
                break
        else:
            passed += 1

    print("\n=== Summary ===")
    print(f"Scripts discovered: {len(scripts)}")
    print(f"Scripts run: {ran}")
    print(f"Scripts completed: {passed}")
    print(f"Scripts failed: {len(failures)}")
    print(f"Outputs in: {output_dir}")

    if failures:
        for script, returncode in failures:
            print(f" - {script.relative_to(REPO_ROOT)}: exit code {returncode}")
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
