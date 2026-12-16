"""Regenerate two-loop B31/B33 EDM projections; never read historical results.

Run with Python from any working directory. All generated integrals and the
gamma5 combinatorics cache are confined to numer_out/.../e3_projection.
The mathematical engine is crosscheck/src/ct2red.py.
"""
from __future__ import annotations

# Imports
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import sys
import time

# Configuration
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
OUT = Path(os.environ.get("BMHV_OUTPUT_ROOT", ROOT / "numer_out")).resolve() / "four_loop_sp_edm/e3_projection"
sys.path.insert(0, str(ROOT / "script/.deps"))


# Functions

def calculate(task: tuple[int, int, int, int]) -> dict:
    n, h, c, order = task
    OUT.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT / "crosscheck/src"))
    import ct2red
    import dirac
    import weingarten

    # The engine otherwise writes its combinatorial trace cache under crosscheck.
    dirac._TPL_FILE = str(OUT / f"e3_gamma5_{os.getpid()}.pkl")
    dirac._TPL_CACHE.clear()
    weingarten._CACHE_FILE = str(OUT / f"e3_weingarten_{os.getpid()}.pkl")
    weingarten._KB.clear()
    o_b = (c, "ext") if order == 0 else ("ext", c)
    cfg = ("22", 1 if c == 3 else 2, 2 if c == 3 else 3, o_b, c)
    _, projected, seconds = ct2red.work((cfg, {(n, h): {0: -1}}))
    record = {"n": n, "h": h, "photon": c, "order": order,
              "projection": projected, "seconds": seconds}
    path = OUT / f"e3_B{n}{h}_c{c}_order{order}.json"
    path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    tasks = [(n, h, c, order) for n, h in ((3, 1), (3, 3))
             for c in (1, 3) for order in (0, 1)]
    started = time.time()
    records = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(calculate, task): task for task in tasks}
        for future in concurrent.futures.as_completed(futures):
            record = future.result()
            records.append(record)
            print(f"B{record['n']}{record['h']} c={record['photon']} "
                  f"order={record['order']}: {record['seconds']:.1f}s", flush=True)
    # Export the freshly generated scalar integrals, not an evaluated coefficient.
    import sympy as sp
    from sympy.printing.mathematica import mathematica_code

    sums: dict[tuple[int, int, str, tuple[int, ...]], sp.Expr] = {}
    for record in records:
        for projection, integrals in record["projection"].items():
            for integral, coefficient in integrals.items():
                family, indices = integral.split("|")
                if family != "F2":
                    raise RuntimeError(f"Unexpected integral family {family}")
                powers = tuple(map(int, indices.split(",")))
                key = (record["n"], record["h"], projection, powers)
                sums[key] = sums.get(key, sp.S.Zero) + sp.sympify(coefficient)
    # Sparse projection maps omit every zero coefficient, including all of B33.
    completed = sorted((r["n"], r["h"], r["photon"], r["order"]) for r in records)
    if completed != sorted(tasks) or not any(key[:2] == (3, 1) for key in sums):
        raise RuntimeError("Incomplete E3 configurations or missing B31 integrals")
    rows = []
    for (n, h, projection, powers), coefficient in sorted(sums.items()):
        coefficient = sp.factor(coefficient)
        if coefficient != 0:
            rows.append("{%d,%d,%s,{%s},%s}" % (
                n, h, json.dumps(projection), ",".join(map(str, powers)),
                mathematica_code(coefficient)))
    (OUT / "e3_projection.m").write_text(
        "{" + mathematica_code([list(key) for key in completed]) + ", {\n"
        + ",\n".join(rows) + "\n}}\n", encoding="utf-8")
    print(f"Wrote {len(rows)} exact integral rows in {time.time() - started:.1f}s", flush=True)

    return 0


# Entry point
if __name__ == "__main__":
    raise SystemExit(main())
