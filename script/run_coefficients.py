"""Calculate c1, c2 and c3 in their physical dependency order."""

# Imports

from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
SCRIPT = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT / "common"))
from runtime import python_command, run_command, run_wolfram, work_root


# Configuration

COEFFICIENTS = SCRIPT / "four_loop_sp_edm/bmhv/evanescent_coefficients"


# Functions

class StageFailed(RuntimeError):
    def __init__(self, name: str, code: int):
        super().__init__(f"{name} stopped with exit status {code}")
        self.code = code if 0 < code < 256 else 1


def python_stage(name: str, path: Path, *arguments: str) -> None:
    if not path.is_file():
        raise FileNotFoundError(path)
    code = run_command(
        python_command(path, *arguments), log=work_root() / "logs" / f"{name}.log"
    )
    if code:
        raise StageFailed(name, code)


def wolfram_stage(name: str, path: Path) -> None:
    if not path.is_file():
        raise FileNotFoundError(path)
    code = run_wolfram(path, log=work_root() / "logs" / f"{name}.log")
    if code:
        raise StageFailed(name, code)


def c2(args) -> None:
    arguments = ["generate", "--workers", str(args.workers)]
    if not args.resume:
        arguments.append("--force")
    python_stage("e2_generate", SCRIPT / "three_loop_tau_edm/e2.py", *arguments)
    wolfram_stage("e2_evaluate", SCRIPT / "three_loop_tau_edm/e2.wl")


def c3(args) -> None:
    output = work_root() / "four_loop_sp_edm/evanescent_coefficients"
    one_loop = [
        output / f"c1_leading_{piece}_integrals.m"
        for piece in ("selfenergy", "E1", "fourfermion", "dipole", "E31")
    ]
    one_loop += [
        output / name
        for name in (
            "c1_leading_E1_tree.m",
            "c1_leading_dipole_tree.m",
            "c1_leading_E31_norms.m",
        )
    ]
    if not args.resume or not all(path.is_file() for path in one_loop):
        python_stage("one_loop_inputs", COEFFICIENTS / "c1_leading_inputs.py")
    if not args.resume or not (output / "c3_projection.m").is_file():
        python_stage(
            "c3_projection", COEFFICIENTS / "c3_projection.py", "--workers", str(args.workers)
        )
    wolfram_stage("c3_leading", COEFFICIENTS / "c3_leading.wl")


def c1_leading(args) -> None:
    prerequisite = work_root() / "four_loop_sp_edm/evanescent_coefficients/c3_leading.wl"
    if not prerequisite.is_file():
        c3(args)
    wolfram_stage("c1_leading", COEFFICIENTS / "c1_leading.wl")


def c1_nlo(args) -> None:
    e2_prerequisite = work_root() / "three_loop_tau_edm/e2_result.wl"
    if not e2_prerequisite.is_file():
        c2(args)
    prerequisite = work_root() / "four_loop_sp_edm/evanescent_coefficients/c1_leading.wl"
    if not prerequisite.is_file():
        c1_leading(args)
    arguments = ["--stage", "all", "--workers", str(args.workers)]
    if args.resume:
        arguments.append("--resume")
    python_stage("c1_nlo", SCRIPT / "four_loop_sp_edm/bmhv/c1_nlo/run.py", *arguments)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage", choices=("all", "c2", "c3", "c1-leading", "c1-nlo"), default="all"
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument(
        "--resume", action="store_true",
        help="Reuse complete diagram/UV stages; reductions still run",
    )
    parser.add_argument("--output-root", help="Override BMHV_OUTPUT_ROOT")
    parser.add_argument("--python", dest="python_executable", help="Override BMHV_PYTHON")
    parser.add_argument("--wolfram", help="Override BMHV_WOLFRAM")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.output_root:
        os.environ["BMHV_OUTPUT_ROOT"] = str(Path(args.output_root).resolve())
    if args.python_executable:
        os.environ["BMHV_PYTHON"] = args.python_executable
    if args.wolfram:
        os.environ["BMHV_WOLFRAM"] = args.wolfram
    stages = {"c2": c2, "c3": c3, "c1-leading": c1_leading, "c1-nlo": c1_nlo}
    selected = list(stages) if args.stage == "all" else [args.stage]
    try:
        for name in selected:
            print(f"\n--- {name} ---", flush=True)
            stages[name](args)
    except StageFailed as error:
        print(str(error), file=sys.stderr)
        return error.code
    except (FileNotFoundError, OSError) as error:
        print(f"Calculation unavailable: {error}", file=sys.stderr)
        return 3
    return 0


# Entry point

if __name__ == "__main__":
    raise SystemExit(main())
