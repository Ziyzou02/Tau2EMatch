"""Generate one-loop BMHV integrals for the leading c1/c3 equations.

Each piece uses a separate interpreter because the mathematical engines keep
external-index conventions in module globals. No historical evaluated output is
loaded. All generated files and gamma5 caches go to numer_out.
"""
from __future__ import annotations

# Imports
import argparse
import concurrent.futures
import os
from pathlib import Path
import subprocess
import sys
import time

# Configuration
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[4]
OUT = Path(os.environ.get("BMHV_OUTPUT_ROOT", ROOT / "numer_out")).resolve() / "four_loop_sp_edm/evanescent_coefficients"
sys.path.insert(0, str(ROOT / "script/.deps"))
PIECES = ("selfenergy", "E1", "fourfermion", "dipole", "E31")


# Functions

def calculate(piece: str, diagram_index: int | None = None):
    OUT.mkdir(parents=True, exist_ok=True)
    os.environ["FL2_XI"] = "1"
    sys.path.insert(0, str(ROOT / "crosscheck/c1_g0_4/src"))
    import fl2
    import dirac
    import weingarten

    dirac._TPL_FILE = str(OUT / f"c1_leading_gamma5_{piece}_{os.getpid()}.pkl")
    dirac._TPL_CACHE.clear()
    weingarten._CACHE_FILE = str(OUT / f"c1_leading_weingarten_{piece}_{os.getpid()}.pkl")
    weingarten._KB.clear()
    result = fl2.Result()
    if piece == "selfenergy":
        import test_se as source
        diagram, _ = source.diagrams()
        import sympy as sp
        fl2.evaluate_1loop(diagram, source.proj, {"p": 1, "m": 1, "tot": 1},
                          [{"p": 1}, {"m": 1}], {("B", "p", "p"): sp.Symbol("P2")}, result)
    elif piece == "E1":
        import e1_tta as source
        for diagram in source.classA(False) + source.classB(False):
            fl2.evaluate_1loop(diagram, source.proj, source.MAXDEG, source.PATS, source.EXTV, result)
        (OUT / "c1_leading_E1_tree.m").write_text(str(source.tree_norm()).replace("**", "^") + "\n", encoding="utf-8")
    elif piece == "fourfermion":
        import e1_ttee as source
        for diagram in source.diagrams(False):
            fl2.evaluate_1loop(diagram, source.proj, {}, [{}], {}, result)
    elif piece == "dipole":
        import oed_two as source
        for diagram in source.classX(False) + source.classW(False):
            fl2.evaluate_1loop(diagram, source.proj, source.MAXDEG, source.PATS, source.EXTV, result)
        from sympy.printing.mathematica import mathematica_code
        tree = source.tree_proj()
        (OUT / "c1_leading_dipole_tree.m").write_text(
            "<|" + ",".join(f'"{key}"->{mathematica_code(value)}' for key, value in tree.items()) + "|>\n",
            encoding="utf-8")
    else:
        import e3_one as source
        n, h = 3, int(piece[-1])
        # c33=0 is a specified bare-basis choice, so its diagonal response
        # is unnecessary. Only E33→E31 could feed the nonzero c31 admixture.
        source.T.BASIS = [(3, 1), (3, 3)] if piece == "E31" else [(3, 1)]
        if diagram_index is not None:
            diagram = source.diagrams(n, h)[diagram_index]
            fl2.evaluate_1loop(diagram, source.T.proj, {}, [{}], {}, result)
            return result.to_sympy()
        combined = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
            futures = {pool.submit(calculate, piece, i): i for i in range(len(source.diagrams(n, h)))}
            for future in concurrent.futures.as_completed(futures):
                for label, terms in future.result().items():
                    for key, value in terms.items():
                        target = combined.setdefault(label, {})
                        target[key] = target.get(key, 0) + value
                print(f"{piece} one-loop diagram {futures[future] + 1}/6 complete", flush=True)
        from sympy.printing.mathematica import mathematica_code
        norms = {"B%d%d" % nh: source.ct2.basis_norm(*nh) for nh in source.T.BASIS}
        (OUT / f"c1_leading_{piece}_norms.m").write_text(
            "<|" + ",".join(f'"{key}"->{mathematica_code(value)}' for key, value in norms.items()) + "|>\n",
            encoding="utf-8")
    fl2.export_wl(combined if piece in ("E31", "E33") else result.to_sympy(),
                  str(OUT / f"c1_leading_{piece}_integrals.m"))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--piece", choices=PIECES + ("E33",),
                        help="E33 is an optional explicit trace check; default uses the Clifford selection proof")
    args = parser.parse_args()
    if args.piece:
        calculate(args.piece)
        return 0
    for piece in PIECES:
        started = time.time()
        subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--piece", piece], check=True)
        print(f"Generated {piece} in {time.time() - started:.1f}s", flush=True)

    return 0


# Entry point
if __name__ == "__main__":
    raise SystemExit(main())
