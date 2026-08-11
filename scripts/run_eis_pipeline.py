#!/usr/bin/env python3
"""Run fitting and Chinese report generation for a portable EIS skill package."""

import argparse
import subprocess
import sys
from pathlib import Path


DEFAULT_GROUPS = ("Li", "MX", "MP", "HG", "ZIF")
SCRIPT_DIR = Path(__file__).resolve().parent


def detect_groups(data_dir, candidates):
    """Keep only requested group folders that contain at least one sample folder."""
    root = Path(data_dir)
    return [
        group for group in candidates
        if (root / group).is_dir() and any(item.is_dir() for item in (root / group).iterdir())
    ]


def result_paths(output_dir, groups):
    return [Path(output_dir) / f"{group}_activation_energy.json" for group in groups]


def run_command(command, cwd):
    print("Running:", " ".join(str(item) for item in command))
    subprocess.run(command, cwd=str(cwd), check=True)


def main():
    parser = argparse.ArgumentParser(
        description="Fit EIS groups and create PNG figures plus a Chinese HTML report"
    )
    parser.add_argument("data_dir", help="Folder containing group/sample/temperature.txt data")
    parser.add_argument("--output-dir", default="output", help="Output directory")
    parser.add_argument("--groups", nargs="*", default=list(DEFAULT_GROUPS),
                        help="Groups to process; defaults to Li MX MP HG ZIF")
    parser.add_argument("--skip-fit", action="store_true",
                        help="Reuse existing JSON files and regenerate figures/report only")
    args = parser.parse_args()

    data_dir = Path(args.data_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    groups = detect_groups(data_dir, args.groups)
    if not groups:
        parser.error("No group folders with sample subfolders were found")
    output_dir.mkdir(parents=True, exist_ok=True)
    results = result_paths(output_dir, groups)

    if not args.skip_fit:
        fitter = SCRIPT_DIR / "eis_activation.py"
        for group, result in zip(groups, results):
            run_command([sys.executable, str(fitter), str(data_dir / group),
                         "--output", str(result)], data_dir)

    missing = [str(path) for path in results if not path.is_file()]
    if missing:
        parser.error("Missing result JSON: " + ", ".join(missing))

    reporter = SCRIPT_DIR / "generate_eis_report.py"
    run_command([sys.executable, str(reporter), str(data_dir), "--results",
                 *map(str, results), "--output-dir", str(output_dir)], data_dir)
    print("Complete:", output_dir / "EIS_Activation_Energy_Report.html")


if __name__ == "__main__":
    main()
