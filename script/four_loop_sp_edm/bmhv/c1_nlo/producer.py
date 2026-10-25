"""Run an original c1 mathematical producer with all writes in this run's work directory."""

# Imports

from __future__ import annotations

import argparse
import ast
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stderr, redirect_stdout
import importlib
import json
import multiprocessing
import os
from pathlib import Path
import re
import runpy
import sys
import tempfile
import time

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[4]
SOURCE = ROOT / "crosscheck/c1_g0_4/src"
sys.path[:0] = [str(ROOT / "script/.deps"), str(SOURCE), str(ROOT / "crosscheck/src")]


# Functions

def graph_source(producer: str, category: str):
    """Construct the source's complete ordered diagram set, without evaluating it."""
    source = importlib.import_module(producer)
    if producer == "e1_ttee" and category == "two":
        source.BASIS = [(3, 1)]
        diagrams = source.diagrams(True, ("std", "pen"))
        if len(diagrams) != 74:
            raise ValueError(f"Expected all 74 standard+open-penguin diagrams, generated {len(diagrams)}")
    elif producer == "e1_tta" and category in ("A", "B"):
        diagrams = source.classA(True) if category == "A" else source.classB(True)
    elif producer == "oed_two" and category in ("X", "W"):
        diagrams = source.classX(True) if category == "X" else source.classW(True)
    else:
        raise ValueError(f"Unsupported graph producer: {producer} {category}")
    return source, diagrams


def fresh_dipole_vertex_pole(work: Path):
    """Read an exact numeric/rational residue, without evaluating arbitrary WL."""
    import sympy as sp
    source = work.parent / "evanescent_coefficients/one_loop_inputs.wl"
    text = source.read_text(encoding="utf-8")
    key = r'"dipole_vertex_pole"\s*->'
    matches = list(re.finditer(key + r'\s*([+-]?\d+(?:\s*/\s*\d+)?)\s*(?=,|\|>)', text))
    if len(re.findall(key, text)) != 1 or len(matches) != 1:
        raise ValueError(f"Expected one exact numeric/rational fresh dipole_vertex_pole in {source}; unsupported values are not replaced")
    return sp.Rational("".join(matches[0].group(1).split())), source


def complete_graph(
    directory: Path,
    index: int,
    canonical_name: str,
    required_sectors: tuple[str, ...] | None = None,
) -> dict | None:
    """A checkpoint exists only after the full graph and its forests finish."""
    try:
        record = json.loads((directory / "completed.json").read_text(encoding="utf-8"))
        text = (directory / "integrals.m").read_text(encoding="utf-8").strip()
        if (record.get("index") == index and record.get("canonical_name") == canonical_name
                and record.get("computed") is True and text.startswith("{") and text.endswith("}")
                and (required_sectors is None or set(required_sectors).issubset(record.get("projection_sectors", ())))
                and all(text.count(a) == text.count(b) for a, b in (("{", "}"), ("[", "]"), ("(", ")")))):
            return record
    except (OSError, ValueError, TypeError):
        pass
    return None


def graph_worker(
    producer: str,
    category: str,
    index: int,
    canonical_name: str,
    directory_name: str,
) -> dict:
    """Windows-spawn entry: pass scalar identifiers, never a module or Diagram."""
    directory = Path(directory_name)
    directory.mkdir(parents=True, exist_ok=True)
    os.chdir(directory)
    os.environ["FL2_XI"] = "1"
    cache = Path(tempfile.mkdtemp(prefix="cache_", dir=directory))
    import dirac
    import weingarten
    dirac._TPL_FILE = str(cache / "g5templates.pkl")
    dirac._TPL_CACHE.clear()
    weingarten._CACHE_FILE = str(cache / "kbar.pkl")
    weingarten._KB.clear()
    started = time.monotonic()
    guard_record = None
    trace_cache_record = None
    outer_jet_record = None
    with (directory / "calculation.log").open("w", encoding="utf-8", buffering=1) as handle:
        with redirect_stdout(handle), redirect_stderr(handle):
            print(f"Graph {index}: {canonical_name}; complete original forest subtraction", flush=True)
            source, diagrams = graph_source(producer, category)
            diagram = diagrams[index]
            if diagram.name != canonical_name:
                raise ValueError(f"Graph ordering changed at {index}: {canonical_name!r} versus {diagram.name!r}")
            import fl2
            if producer in ("oed_two", "e1_ttee"):
                sys.path.insert(0, str(ROOT / "script/common"))
            if producer == "oed_two":
                from dirac_optimizations import make_odd_trace_guard
                guarded_trace = make_odd_trace_guard(fl2.trace_closed, fl2.G5)
                fl2.trace_closed = guarded_trace
            elif producer == "e1_ttee":
                from dirac_optimizations import make_trace_nog5_cache
                cached_trace_nog5 = make_trace_nog5_cache(dirac.trace_nog5, lambda: dirac.BARRED, maxsize=2048)
                dirac.trace_nog5 = cached_trace_nog5
            result = fl2.Result()
            if producer == "e1_ttee":
                fl2.evaluate(diagram, source.proj, {}, [{}], {}, result)
            elif producer == "e1_tta":
                maxdeg = {"p": 1, "pp": 1, "tot": 2}
                patterns = [{"p": 1, "pp": 1}]
                fl2.evaluate(diagram, source.proj, maxdeg, patterns, source.EXTV, result)
                outer_jet_record = {"max_degree": maxdeg, "patterns": patterns,
                    "mathematical_reason": "The E1 scalar projector adds one p and one pp. Pure degree-two p or pp jets are proportional to p^2*(p.pp) or pp^2*(p.pp), which vanish at p^2=pp^2=0; the mixed jet retains the physical (p.pp)^2 term.",
                    "forest_taylor_scope": "Only the outer graph/reduced-graph Taylor jet is restricted. subgraph_ct computes its complete local counterterm independently of these arguments; its intrinsic degrees and the full forest sum are unchanged.",
                    }
            else:
                fl2.evaluate(diagram, source.proj, source.MAXDEG, source.PATS, source.EXTV, result)
            temporary = directory / "integrals.part.m"
            fl2.export_wl(result.to_sympy(), str(temporary))
            temporary.replace(directory / "integrals.m")
            if producer == "oed_two":
                guard_record = {"statistics": dict(guarded_trace.trace_guard_statistics),
                    "mathematical_reason": "In BMHV each gamma5 represents four barred gammas, so a closed word with an odd number of ordinary i/v gamma slots has zero trace.",
                    "forwarding": "Even words and all words containing an unrecognized slot are passed unchanged to the original trace_closed.",
                    "gamma5_slot": repr(fl2.G5)}
                print("Odd trace guard:", json.dumps(guard_record), flush=True)
            elif producer == "e1_ttee":
                trace_cache_record = {"cache_info": cached_trace_nog5.cache_info()._asdict(),
                    "statistics": dict(cached_trace_nog5.trace_cache_statistics),
                    "mathematical_reason": "For the fixed Clifford engine an ordinary trace is an exact function of the complete slot word and barred-index state; both are included in the cache key.",
                    "key": "full materialized slot tuple and frozen BARRED snapshot, evaluated within one isolated graph process",
                    "return_copy": "Cached immutable items are returned as a fresh dictionary on every call, so caller mutation cannot alter a later trace.",
                    "forwarding": "Unrecognized inputs are passed to the original function; original exceptions propagate without caching."}
                print("Ordinary trace cache:", json.dumps(trace_cache_record), flush=True)
            elif producer == "e1_tta":
                print("Outer kinematic jet:", json.dumps(outer_jet_record), flush=True)
    record = {"index": index, "canonical_name": canonical_name, "computed": True,
              "seconds": time.monotonic() - started, "producer": producer, "category": category,
              "projection_sectors": (["B31"] if producer == "e1_ttee" else
                                     ["E1"] if producer == "e1_tta" else ["T1", "T2", "T3"]),
              "method": "original fl2.evaluate, including all local forest counterterms", "output": f"results/graphs/{producer}_{category}/g{index:03d}/integrals.m", "path_base": "work_directory"}
    if guard_record is not None:
        record["odd_trace_guard"] = guard_record
    if trace_cache_record is not None:
        record["trace_nog5_cache"] = trace_cache_record
    if outer_jet_record is not None:
        record["outer_kinematic_jet"] = outer_jet_record
    temporary_record = directory / "completed.part.json"
    temporary_record.write_text(json.dumps(record, indent=2), encoding="utf-8")
    temporary_record.replace(directory / "completed.json")
    return record


def parallel_graphs(work: Path, producer: str, category: str) -> None:
    """Checkpoint each exact graph, then concatenate in source enumeration order."""
    workers = int(os.environ.get("BMHV_C1_GRAPH_WORKERS", "2"))
    if workers < 1:
        raise ValueError("BMHV_C1_GRAPH_WORKERS must be positive")
    resume = os.environ.get("BMHV_C1_GRAPH_RESUME", "0").lower() in ("1", "true", "yes")
    _, diagrams = graph_source(producer, category)
    required_sectors = ("B31",) if producer == "e1_ttee" else None
    names = [diagram.name for diagram in diagrams]
    if len(set(names)) != len(names):
        raise ValueError("Source graph names are not unique; checkpoint identity needs disambiguation")
    base = work / "results/graphs" / f"{producer}_{category}"
    base.mkdir(parents=True, exist_ok=True)
    manifest = {"producer": producer, "category": category, "graph_count": len(names),
                "workers": workers, "checkpoint_resume_requested": resume,
                "projection_sectors": (["B31"] if producer == "e1_ttee" else
                                       ["E1"] if producer == "e1_tta" else ["T1", "T2", "T3"]),
                "graphs": [{"index": index, "canonical_name": name, "directory": f"g{index:03d}"} for index, name in enumerate(names)],
                "aggregation": "concatenate exact per-graph WL rows in index order; later evaluator sums equal keys"}
    (base / "graph_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Full {producer} {category} graph set: {len(names)}; graph workers={workers}; checkpoint resume={resume}", flush=True)
    complete = {}
    pending = []
    for index, name in enumerate(names):
        directory = base / f"g{index:03d}"
        checkpoint = complete_graph(directory, index, name, required_sectors) if resume else None
        if checkpoint is not None:
            complete[index] = checkpoint
            print(f"Resume graph {index}: {name}", flush=True)
        else:
            pending.append((index, name, directory))
    # One task per process keeps global barred-index conventions and growing
    # symbolic caches isolated. Spawn works without pickling source modules.
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context("spawn"),
        max_tasks_per_child=1,
    ) as pool:
        futures = {
            pool.submit(graph_worker, producer, category, index, name, str(directory)): index
            for index, name, directory in pending
        }
        for future in as_completed(futures):
            try:
                record = future.result()
            except BaseException:
                failed_index = futures[future]
                print(f"Graph {failed_index} failed; no aggregate is written", flush=True)
                for queued in futures:
                    queued.cancel()
                if hasattr(pool, "terminate_workers"):
                    pool.terminate_workers()
                else:
                    pool.shutdown(wait=True, cancel_futures=True)
                raise
            complete[record["index"]] = record
            print(f'Graph {record["index"]}: {record["canonical_name"]}; {record["seconds"]:.1f}s; {len(complete)}/{len(names)} complete', flush=True)
    bodies = []
    for index, name in enumerate(names):
        directory = base / f"g{index:03d}"
        if complete_graph(directory, index, name, required_sectors) is None:
            raise RuntimeError(f"Incomplete graph {index}; aggregate is not written")
        body = (directory / "integrals.m").read_text(encoding="utf-8").strip()[1:-1].strip()
        if body:
            bodies.append(body)
    filename = "e1_ttee_2loop_all.m" if producer == "e1_ttee" else f"{producer}_2loop_{category}.m"
    temporary = work / "results" / (filename + ".part")
    temporary.write_text("{" + ",\n".join(bodies) + "}\n", encoding="utf-8")
    temporary.replace(work / "results" / filename)
    (base / "graph_summary.json").write_text(json.dumps({"graph_count": len(names), "completed_graphs": [complete[index] for index in range(len(names))],
        "aggregate": (Path("results") / filename).as_posix(), "path_base": "work_directory", "aggregation_order": "ascending source graph index"}, indent=2), encoding="utf-8")
    print(f"All {len(names)} graphs aggregated deterministically -> results/{filename}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--diagram", type=int)
    parser.add_argument("producer", choices=("e1_three", "e1_ct1", "e1_tta", "e1_ttee", "oed_two", "oed_kterm", "collect", "json2m"))
    parser.add_argument("arguments", nargs="*")
    args = parser.parse_args()
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    os.chdir(work)
    (work / "results").mkdir(exist_ok=True)
    cache_tag = args.producer + (f"_{args.diagram}" if args.diagram is not None else "_" + "_".join(args.arguments))
    (work / "cache").mkdir(exist_ok=True)
    # A killed producer may leave a partial pickle. A new attempt always starts
    # an empty cache; only completed numerical/algebraic producer outputs resume.
    cache = Path(tempfile.mkdtemp(prefix=re.sub(r"[^A-Za-z0-9_.-]", "_", cache_tag) + "_", dir=work / "cache"))
    os.environ["FL2_XI"] = "1"
    # The source modules otherwise write next to crosscheck/. Redirect before
    # any gamma algebra is called, including when a source imports another one.
    import dirac
    import weingarten
    dirac._TPL_FILE = str(cache / "g5templates.pkl")
    dirac._TPL_CACHE.clear()
    weingarten._CACHE_FILE = str(cache / "kbar.pkl")
    weingarten._KB.clear()
    if args.producer == "e1_three":
        if args.diagram is None or not 0 <= args.diagram < 18:
            parser.error("e1_three requires --diagram 0..17")
        # Each diagram is an ordinary import in its own interpreter. This also
        # avoids runpy/multiprocessing pickling problems on Windows.
        import e1_three
        number = args.diagram
        output = work / "results/e1_three"
        output.mkdir(exist_ok=True)
        n, config, result, elapsed = e1_three.work((number, e1_three.configs()[number]))
        (output / f"d{n:02d}.json").write_text(json.dumps({"config": [config[0], [str(x) for x in config[1]]], "proj": result, "sec": elapsed}), encoding="utf-8")
        print(f"Generated diagram {n}; elapsed {elapsed:.1f}s", flush=True)
        return
    if args.producer == "e1_ttee":
        if args.arguments != ["two"]:
            parser.error("this entry generates the full two-loop four-fermion set: use e1_ttee two")
        parallel_graphs(work, "e1_ttee", "two")
        return
    if args.producer == "oed_two" and args.arguments in (["X"], ["W"]):
        parallel_graphs(work, "oed_two", args.arguments[0])
        return
    if args.producer == "e1_tta" and args.arguments in (["A"], ["B"]):
        parallel_graphs(work, "e1_tta", args.arguments[0])
        return
    if args.producer == "e1_ct1":
        import e1_ct1 as source
        import sympy as sp
        poles = source.poles((1, 1))
        (work / "results/ct1_poles.json").write_text(json.dumps(poles, indent=1), encoding="utf-8")
        # The one-photon exchange can reach ranks 1 and 3 only. Compute all
        # those UV pairings, then feed back only sectors with an actual nonzero
        # simple-pole residue; zero MS counterterms need no two-loop matrix ME.
        active = [ast.literal_eval(key) for key, coefficients in poles["total"].items()
                  if sp.simplify(sp.sympify(coefficients.get("-1", "0"))) != 0]
        matrix = {}
        for sector in active:
            started = time.monotonic()
            matrix[str(sector)] = source.me2(sector)
            print("Fresh two-loop counterterm feedback", sector, f"{time.monotonic() - started:.1f}s", flush=True)
        (work / "results/me2_Btilde.json").write_text(json.dumps(matrix, indent=1), encoding="utf-8")
        values = {}
    else:
        extra = list(args.arguments)
        if args.producer == "oed_kterm":
            zv_fresh, zv_source = fresh_dipole_vertex_pole(work)
            extra = ["--recompute"]  # never use an older PoleP pickle
        sys.argv = [str(SOURCE / (args.producer + ".py")), *extra]
        values = runpy.run_path(sys.argv[0], run_name="__main__")
    if args.producer == "oed_kterm":
        import sympy as sp
        from sympy.printing.mathematica import mathematica_code
        # Form K from the computed projections and the one-loop vertex residue.
        value = sp.simplify(sp.expand(values["rK"][0] - zv_fresh * values["rO"][0]))
        record = {
            "Kterm": str(value),
            "FreshZVertex": str(zv_fresh),
            "FreshZVertexSource": Path(os.path.relpath(zv_source, work)).as_posix(),
            "PolePProjection": [str(x) for x in values["rK"]],
            "PhysicalDipoleProjection": [str(x) for x in values["rO"]],
        }
        wl = '<|"Kterm" -> ' + mathematica_code(value)
        wl += ', "FreshZVertex" -> ' + mathematica_code(zv_fresh)
        wl += ', "FreshZVertexSource" -> ' + json.dumps(Path(os.path.relpath(zv_source, work)).as_posix(), ensure_ascii=False)
        wl += '|>\n'
        (work / "results/oed_kterm.wl").write_text(wl, encoding="utf-8")
        (work / "results/oed_kterm.json").write_text(
            json.dumps(record, indent=2) + "\n", encoding="utf-8"
        )
        print("K =", value, "; dipole vertex residue =", zv_fresh, flush=True)
    elif args.producer == "e1_ct1":
        import sympy as sp
        from sympy.printing.mathematica import mathematica_code
        total = json.loads((work / "results/ct1_poles.json").read_text(encoding="utf-8"))["total"]
        rows = []
        for key, coefficients in total.items():
            if "-1" in coefficients:
                n, h = ast.literal_eval(key)
                pole = sp.sympify(coefficients["-1"], locals={"pi": sp.pi})
                if pole != 0:
                    rows.append("{{%d,%d},%s}" % (n, h, mathematica_code(pole)))
        (work / "results/ct1_simple_poles.wl").write_text("{" + ",".join(rows) + "}\n", encoding="utf-8")


if __name__ == "__main__":
    main()
