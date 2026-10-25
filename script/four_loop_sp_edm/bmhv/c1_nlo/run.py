"""Fresh c1(g0) NLO calculation. Run after c2, c3 and the leading c1 solution."""

# Imports

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT / "script/.deps"), str(ROOT / "script")]
from common.runtime import python_command, run_command, run_wolfram


# Configuration

HERE = Path(__file__).resolve().parent
TASKS = (
    ("e1_ct1", ()),
    ("e1_tta", ("A",)),
    ("e1_tta", ("B",)),
    ("e1_ttee", ("two",)),
    ("oed_two", ("X",)),
    ("oed_two", ("W",)),
    ("oed_kterm", ()),
)


# Functions


def complete_outputs(
    work: Path,
    name: str,
    arguments: tuple[str, ...],
    number: int | None,
) -> bool:
    """Resume only complete producer outputs in this explicitly selected run."""
    try:
        def wl(name: str) -> bool:
            text = (work / name).read_text(encoding="utf-8").strip()
            return bool(text) and text.endswith(("}", "|>")) and all(
                text.count(a) == text.count(b)
                for a, b in (("{", "}"), ("[", "]"), ("(", ")"))
            )
        if name == "e1_three":
            record = json.loads((work / f"results/e1_three/d{number:02d}.json").read_text(encoding="utf-8"))
            return isinstance(record.get("config"), list) and isinstance(record.get("proj"), dict) and bool(record["proj"])
        if name == "e1_ct1":
            poles = json.loads((work / "results/ct1_poles.json").read_text(encoding="utf-8"))
            matrix = json.loads((work / "results/me2_Btilde.json").read_text(encoding="utf-8"))
            import sympy as sp
            required = [key for key, value in poles["total"].items() if sp.simplify(sp.sympify(value.get("-1", "0"))) != 0]
            return bool(required) and all(key in matrix for key in required) and wl("results/ct1_simple_poles.wl")
        if name == "oed_kterm":
            record = json.loads((work / "results/oed_kterm.json").read_text(encoding="utf-8"))
            return "Kterm" in record and wl("results/oed_kterm.wl")
        if name in ("e1_tta", "e1_ttee", "oed_two"):
            tag = "all" if name == "e1_ttee" else arguments[0]
            return wl(f"results/{name}_2loop_{tag}.m")
        # Collection/conversion is cheap and is rebuilt from the selected raw
        # files even on resume, so no aggregate predating a recomputed job wins.
        return False
    except (OSError, ValueError, TypeError, KeyError):
        return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("generate", "reduce", "evaluate", "all"), default="all")
    parser.add_argument("--workers", type=int, default=1, help="parallel bare diagrams and per-graph workers within each sequential two-loop class")
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--resume", action="store_true", help="reuse complete producer outputs in this selected numer_out run; incomplete jobs are recomputed")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    output_root = Path(os.environ.get("BMHV_OUTPUT_ROOT", ROOT / "numer_out")).resolve()
    work = output_root / "four_loop_sp_edm/c1_nlo"
    if args.plan:
        print("generate: fresh e1_three d00..d17; e1_ct1; E1 two-loop A+B; E1 fourfermion two (standard+open-penguin); dipole X+W; K --recompute")
        print("reduce: fresh LiteRed F3 and equal-mass V3 through script/three_loop_tau_edm/reduction.wl")
        print("evaluate: new r1/UV evaluator and assembly, reading fresh one_loop_inputs.wl/c1_leading.wl and this run's K")
        print("work:", work)
        return 0
    if args.stage in ("all", "evaluate"):
        required = [output_root / "three_loop_tau_edm/e2_result.wl"]
        required += [output_root / "four_loop_sp_edm/evanescent_coefficients" / name
                     for name in ("one_loop_inputs.wl", "c1_leading.wl")]
        missing = [str(path) for path in required if not path.is_file()]
        if missing:
            raise FileNotFoundError("Run the E2 and leading-coefficient stages first: " + "; ".join(missing))
    import sympy
    import gmpy2
    import mpmath
    print("Dependencies:", sympy.__version__, gmpy2.version(), mpmath.__version__, flush=True)
    work.mkdir(parents=True, exist_ok=True)
    env = {"BMHV_C1_NLO_WORK": str(work), "BMHV_PROJECT_ROOT": str(ROOT)}
    if args.stage in ("generate", "all"):
        results = work / "results"
        if not args.resume and results.exists() and any(results.iterdir()):
            raise FileExistsError("generate requires an empty results directory; use a new BMHV_OUTPUT_ROOT for a fresh run")
        results.mkdir(exist_ok=True)
        def produce(
            item: tuple[str, tuple[str, ...]],
            number: int | None = None,
        ) -> int:
            name, arguments = item
            if args.resume and complete_outputs(work, name, arguments, number):
                print("Resume complete producer:", name, arguments, number, flush=True)
                return 0
            command = python_command(HERE / "producer.py", "--work-dir", str(work))
            if number is not None:
                command += ["--diagram", str(number)]
            command += [name, *arguments]
            tag = re.sub(r"[^A-Za-z0-9_.-]", "_", name + (f"_{number:02d}" if number is not None else "_" + "_".join(arguments)))
            return run_command(
                command,
                cwd=work,
                extra_env={
                    "BMHV_C1_GRAPH_WORKERS": str(args.workers),
                    "BMHV_C1_GRAPH_RESUME": "1" if args.resume else "0",
                },
                log=work / "logs" / (tag + ".log"),
            )
        # Independent subprocesses are portable across Windows spawn semantics.
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            codes = list(pool.map(lambda n: produce(("e1_three", ()), n), range(18)))
        if any(codes):
            return next(code for code in codes if code)
        for item in TASKS:
            code = produce(item)
            if code:
                return code
        for item in (("collect", ("results/e1_three/d*.json", "results/e1_three_all.m")), ("json2m", ("results/me2_Btilde.json", "results/me2_Btilde.m"))):
            code = produce(item)
            if code:
                return code
    if args.stage in ("reduce", "all"):
        code = run_wolfram(HERE / "reduce.wl", extra_env=env, log=work / "logs/reduce.log")
        if code:
            return code
    if args.stage in ("evaluate", "all"):
        return run_wolfram(HERE / "evaluate.wl", extra_env=env, log=work / "logs/evaluate.log")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ImportError, FileNotFoundError, FileExistsError, ValueError) as error:
        print("c1 NLO dependency/input error:", error, file=sys.stderr)
        raise SystemExit(2)
