"""Fresh three-loop hatted-dipole diagrams, using the exact crosscheck engine.

All generated diagrams, algebra caches and reductions belong to numer_out.
No historical diagram, integral or reduction result is read.
"""
from __future__ import annotations

# Imports
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import importlib
from itertools import permutations, product
import json
import os
from pathlib import Path
import sys
import time

# Configuration
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
DEPS = ROOT / "script" / ".deps"
if DEPS.is_dir():
    sys.path.insert(0, str(DEPS))


# Functions

def output_directory(value: str | None = None) -> Path:
    """BMHV_OUTPUT_ROOT denotes the common work root, not the sector directory."""
    base = Path(value or os.environ.get("BMHV_OUTPUT_ROOT", ROOT / "numer_out"))
    return base.resolve() / "three_loop_tau_edm"


def engine(output: Path):
    # Redirect the two engine-managed disk caches before the first trace/average.
    source = ROOT / "crosscheck" / "src"
    sys.path.insert(0, str(source))
    cache = output / "algebra_cache" / str(os.getpid())
    cache.mkdir(parents=True, exist_ok=True)
    dr = importlib.import_module("dirac")
    dr._TPL_FILE = str(cache / "g5templates.pkl")
    dr._TPL_CACHE.clear()
    wg = importlib.import_module("weingarten")
    wg._CACHE_FILE = str(cache / "kbar.pkl")
    wg._KB.clear()
    return importlib.import_module("e2_three")


def generate_one(index: int, output: str) -> dict:
    out = Path(output)
    module = engine(out)
    started = time.time()
    number, label, projections, elapsed = module.work(index)
    return {
        "diagram_index": number,
        "label": list(map(str, label)),
        "projection_integrals": projections,
        "elapsed_seconds": elapsed,
        "started_unix_seconds": started,
        "scope": "Fresh BMHV trace, q and electron mass/momentum jets, isotropic average and F3 mapping",
    }


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def generate(args) -> int:
    out = output_directory(args.output_root)
    out.mkdir(parents=True, exist_ok=True)
    module = engine(out)
    expected = [n for n, row in enumerate(module.t3.diagrams()) if row[0] == "ii"]
    if len(expected) != 18 or len(set(expected)) != 18:
        raise RuntimeError("The current transfer generator must supply eighteen internal-dipole diagrams")
    selected = expected if not args.diagrams else [int(n) for n in args.diagrams.split(",")]
    if args.limit is not None:
        selected = selected[:args.limit]
    if not selected or not set(selected) <= set(expected) or len(selected) != len(set(selected)):
        raise ValueError("Select distinct case-(ii) diagram indices from " + repr(expected))
    directory = out / "E2"
    directory.mkdir(exist_ok=True)
    jobs = [n for n in selected if args.force or not (directory / f"diag{n:02d}.json").is_file()]
    started = time.time()
    write_json(out / "e2_generation_status.json", {
        "stage": "running", "expected_indices": expected, "selected_indices": selected,
        "python": sys.executable, "python_version": sys.version, "workers": args.workers,
        "scope": "Fresh diagram generation only; no integral reduction or finite operator condition yet",
    })
    if args.workers == 1:
        for n in jobs:
            print(f"E2 diagram {n}: starting", flush=True)
            record = generate_one(n, str(out))
            write_json(directory / f"diag{n:02d}.json", record)
            print(f"E2 diagram {n}: {record['elapsed_seconds']:.3f} s", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(generate_one, n, str(out)): n for n in jobs}
            for future in as_completed(futures):
                record = future.result()
                write_json(directory / f"diag{record['diagram_index']:02d}.json", record)
                print(f"E2 diagram {record['diagram_index']}: {record['elapsed_seconds']:.3f} s", flush=True)
    present = [n for n in expected if (directory / f"diag{n:02d}.json").is_file()]
    write_json(out / "e2_generation_status.json", {
        "stage": "complete" if present == expected else "partial", "expected_indices": expected,
        "completed_indices": present, "elapsed_seconds": time.time() - started,
        "historical_results_used": False,
        "scope": "Hatted vertex through exact scalar integral coefficients; reduction and MS forest scope are separate",
    })
    if present == expected:
        collect(out, expected)
    return 0


def collect(out: Path, expected: list[int]) -> None:
    rows, targets = [], set()
    module = engine(out)
    for n in expected:
        record = json.loads((out / "E2" / f"diag{n:02d}.json").read_text(encoding="utf-8"))
        if record["diagram_index"] != n or record["label"] != list(map(str, module.t3.diagrams()[n][1])):
            raise RuntimeError(f"Diagram label does not agree with the current graph enumeration: {n}")
        for projection, integrals in record["projection_integrals"].items():
            for indices, coefficient in sorted(integrals.items()):
                powers = tuple(map(int, indices.split(",")))
                if len(powers) != 6:
                    raise RuntimeError("Expected six F3 denominator powers")
                targets.add(powers)
                rows.append("{" + json.dumps(projection) + ",F3,{" + indices + "},(" + coefficient + ")}")
    (out / "E2_all.m").write_text("{\n" + ",\n".join(rows) + "\n}\n", encoding="utf-8")
    (out / "E2_targets.wl").write_text("{" + ",".join(
        "j[F3," + ",".join(map(str, target)) + "]" for target in sorted(targets)) + "}\n", encoding="utf-8")
    write_json(out / "e2_scalar_summary.json", {
        "diagram_count": len(expected), "scalar_rows": len(rows), "distinct_integrals": len(targets),
        "family": "F3", "propagators": ["l^2-1", "(l+k1)^2-1", "(l+k1+k2)^2-1", "k1^2", "k2^2", "(k1+k2)^2"],
        "normalization": "d_e/c_E2=(m/M)*(alpha/pi)^3*X; X=(I/64)*(a1-I*b2), b2=-(-t1+5*t2-t3)/288",
        "historical_results_used": False,
    })
    lower_photon_inputs(out, module)
    print(f"Collected {len(expected)} diagrams and {len(targets)} fresh scalar integrals", flush=True)


def lower_photon_inputs(out: Path, module) -> dict:
    """Exact lower-photon checks and an explicit leading-static UV inventory.

    This is not a calculation of the full off-shell operator mixing matrix.
    The reversed triangle is evaluated with the exact BMHV gamma5 engine.
    """
    dr = importlib.import_module("dirac")
    amp = module.amp
    momentum = amp.Mom(["k"])
    vertex = module.hat_dipole(momentum, "a", {"k": 1})["opts"]["0"]
    kname = momentum.name({"k": 1})
    zero_hat_momentum = defaultdict(Fraction)
    for coefficient, slots, scalars, _ in vertex:
        normalized_slots = tuple(
            (slot[0], slot[1], 1) if slot[0] == "v" and slot[1] == kname else slot
            for slot in slots)
        normalized_scalars = tuple(
            (scalar[0], scalar[1], scalar[2], 1)
            if scalar[0] == "V" and scalar[1] == kname else scalar
            for scalar in scalars)
        zero_hat_momentum[(normalized_slots, normalized_scalars)] += coefficient
    momentum_zero = all(value == 0 for value in zero_hat_momentum.values())

    def trace_word(slots, scalars):
        position = slots.index(amp.G5)
        rotated = slots[position + 1:] + slots[:position]
        result = defaultdict(Fraction)
        for monomial, coefficient in dr.trace_g5(rotated).items():
            for key, value in dr.contract(list(monomial) + scalars, coefficient).items():
                # The production engine contracts epsilon tensors against
                # projectors; this open-tensor check must also canonicalize
                # the order of the one remaining free epsilon tensor.
                canonical, sign = [], 1
                for factor in key:
                    if factor[0] == "E":
                        epsilon_slots = factor[1:]
                        ordered = sorted(epsilon_slots)
                        if len(set(ordered)) != 4:
                            sign = 0
                            break
                        sign *= dr.perm_sign([ordered.index(slot) for slot in epsilon_slots])
                        canonical.append(("E", *ordered))
                    else:
                        canonical.append(factor)
                result[tuple(sorted(canonical))] += sign * value
        return result

    def four_dimensional_tensor_zero(polynomial):
        """Prove a remaining open barred tensor by exact component polynomials.

        The trace engine does not implement Schouten relations for an open
        epsilon tensor. Expanding all 4^3 free-index components in independent
        symbolic vector coordinates supplies those relations without sampling.
        A residual involving any unprojected metric/vector is rejected.
        """
        import sympy as sp
        nonzero = {key: value for key, value in polynomial.items() if value}
        if not nonzero:
            return True
        vectors = set()
        for monomial in nonzero:
            for factor in monomial:
                kind = factor[0]
                if kind == "B":
                    vectors.update(factor[1:])
                elif kind == "E":
                    vectors.update(slot[1] for slot in factor[1:] if slot[0] == "v")
                elif kind == "V" and factor[3] == 1:
                    vectors.add(factor[1])
                elif kind == "G" and factor[3] == 1:
                    pass
                else:
                    return False
        coordinates = {name: sp.symbols(f"v{n}_0:4") for n, name in enumerate(sorted(vectors))}
        epsilon_permutations = [(p, dr.perm_sign(p)) for p in permutations(range(4))]
        for components in product(range(4), repeat=3):
            indices = dict(zip(("a", "b", "mu"), components))
            def factor_value(factor):
                kind = factor[0]
                if kind == "B":
                    return sum(x * y for x, y in zip(coordinates[factor[1]], coordinates[factor[2]]))
                if kind == "V":
                    return coordinates[factor[1]][indices[factor[2]]]
                if kind == "G":
                    return int(indices[factor[1]] == indices[factor[2]])
                slots = [[int(j == indices[slot[1]]) for j in range(4)] if slot[0] == "i"
                         else coordinates[slot[1]] for slot in factor[1:]]
                return sum(sign * sp.prod(slots[j][p[j]] for j in range(4))
                           for p, sign in epsilon_permutations)
            expression = sum(sp.Rational(value.numerator, value.denominator) *
                             sp.prod(factor_value(factor) for factor in monomial)
                             for monomial, value in nonzero.items())
            if sp.expand(expression) != 0:
                return False
        return True

    triangle_checks = []
    physical_vertex = amp.dipole_vertex(momentum, "a", {"k": 1})["opts"]["0"]
    for vertex_kind, triangle_vertex in (("hatted_E2", vertex), ("physical_tau_dipole", physical_vertex)):
        for choices in product((0, 1), repeat=3):
            propagators = [[("v", f"r{j}", 0)] if use_vector else []
                           for j, use_vector in enumerate(choices)]
            forward, reverse = defaultdict(Fraction), defaultdict(Fraction)
            for coefficient, dipole_slots, scalars, _ in triangle_vertex:
                direct = (dipole_slots + propagators[0] + [("i", "b", 0)] +
                          propagators[1] + [("i", "mu", 1)] + propagators[2])
                reversed_word = (dipole_slots + propagators[2] + [("i", "mu", 1)] +
                                 propagators[1] + [("i", "b", 0)] + propagators[0])
                for key, value in trace_word(direct, scalars).items():
                    forward[key] += coefficient * value
                sign = (-1) ** sum(choices)  # S(r) -> S(-r); mass stays fixed.
                for key, value in trace_word(reversed_word, scalars).items():
                    reverse[key] += sign * coefficient * value
            residual = {key: forward[key] + reverse[key] for key in set(forward) | set(reverse)}
            triangle_checks.append({"vertex": vertex_kind, "propagator_numerator_choices": list(choices),
                                    "reversed_orientations_cancel": four_dimensional_tensor_zero(residual),
                                    "method": "exact BMHV trace; remaining open barred Schouten identities checked as all 64 symbolic components"})
    # In the two-photon CP-odd tensor, covariant loop integration leaves only
    # the probe vector. Verify its possible epsilon structure with that vector
    # repeated; this is a tensor argument, not a pointwise integrand assertion.
    two_photon_residual = defaultdict(Fraction)
    for choices in product((0, 1), repeat=2):
        propagators = [[("v", kname, 1)] if use_vector else [] for use_vector in choices]
        for coefficient, dipole_slots, scalars, _ in physical_vertex:
            slots = dipole_slots + propagators[0] + [("i", "mu", 1)] + propagators[1]
            for key, value in trace_word(slots, scalars).items():
                two_photon_residual[(choices, key)] += coefficient * value
    checks = {"BarredMomentumMakesHattedDipoleVertexZero": momentum_zero,
              "ThreePhotonChargeConjugateTracesCancel": all(
                  row["reversed_orientations_cancel"] for row in triangle_checks),
              "PhysicalDipoleTwoPhotonCPoddTensorZero": all(v == 0 for v in two_photon_residual.values())}
    inventory = [
        {"class": "E2 on the measured barred photon", "disposition": "identically zero: hatted external photon index/momentum"},
        {"class": "one exchanged photon (two-photon tau tensor)",
         "disposition": "for the direct E2 vertex the exchanged momentum equals the barred probe transfer, hence its hatted momentum is zero; more generally a CP-odd two-photon tensor with the single barred momentum is proportional to epsilon(q,q) and vanishes",
         "exact_checks": ["BarredMomentumMakesHattedDipoleVertexZero", "PhysicalDipoleTwoPhotonCPoddTensorZero"]},
        {"class": "two exchanged photons (three-photon tau tensor)",
         "disposition": "opposite tau orientations cancel by charge conjugation after reversing loop routing",
         "exact_check": "ThreePhotonChargeConjugateTracesCancel"},
        {"class": "ordinary tau field, mass or dimension-five dipole counterterm",
         "disposition": "at total three loops the remaining electron transfer has at most two exchanged photons; the two-photon CP-odd tensor or three-photon charge-conjugation cancellation applies, including a physical barred dipole counterterm"},
        {"class": "dimension-five E2 to a local four-fermion counterterm",
         "superficial_degree": 4 + (5 - 4) - 4 * 1.5,
         "disposition": "negative degree; a dimension-six counterterm would require an inverse mass, excluded by local UV power counting"},
        {"class": "one-loop tau four-photon subgraph",
         "superficial_degree": 4 + (5 - 4) - 4,
         "disposition": "degree one; the full photon-position sum is transverse at each leg, so no allowed local four-photon polynomial of this degree exists"},
        {"class": "overall leading-static electron projection",
         "superficial_degree_after_q_and_chiral_jets": 4 + (5 - 4) - (2 * 1.5 + 1) - 1 - 1,
         "disposition": "negative degree after the q and electron mass/momentum jets"},
    ]
    result = {"checks": checks, "all_passed": all(checks.values()),
              "triangle_trace_checks": triangle_checks, "counterterm_inventory": inventory,
              "inventory_status": "Explicit diagram-class/local UV argument; the inventory entries are not an automated subtraction of a full off-shell mixing matrix.",
              "scope": "Leading-static three-loop electron projection. Exact lower-photon vertex/C traces plus explicit local UV power-counting inventory; not a full off-shell mixing-matrix calculation.",
              "full_operator_mixing_matrix_computed": False}
    write_json(out / "e2_lower_photon_inputs.json", result)
    if not result["all_passed"]:
        raise RuntimeError("Independent lower-photon E2 checks failed")
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    p = commands.add_parser("generate")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--diagrams", help="Comma-separated actual transfer-generator indices; case (ii) only")
    p.add_argument("--limit", type=int, help="Generate only the first N selected diagrams for a pilot")
    p.add_argument("--force", action="store_true", help="Recompute selected generated diagram records")
    p.add_argument("--output-root")
    args = parser.parse_args()
    if args.mode == "generate" and args.workers < 1:
        parser.error("--workers must be positive")
    try:
        return generate(args)
    except ModuleNotFoundError as error:
        print(f"Dependency unavailable: {error}. Install sympy, gmpy2 and mpmath for this Python, or into script/.deps.", file=sys.stderr)
        return 3


# Entry point
if __name__ == "__main__":
    raise SystemExit(main())
