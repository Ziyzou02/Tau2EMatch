"""Run the retained calculations without treating cached assembly as a fresh derivation.

No computation is performed by --plan or --check. Paths in the recipe are local
project paths. Each source runs in a fresh process; mathematical code stays in
its existing file. See crosscheck/coverage.md for the distinction between
required coefficient results and optional scheme-consistency studies.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
RECIPE = ROOT / "script/reproduction.json"
sys.dont_write_bytecode = True


def local_path(value: str) -> Path:
    path = PurePosixPath(value)
    if path.is_absolute() or ".." in path.parts or re.match(r"^[A-Za-z]:", value) or "\\" in value:
        raise ValueError(f"Recipe path must be project relative: {value}")
    target = ROOT.joinpath(*path.parts).resolve()
    if not target.is_relative_to(ROOT):
        raise ValueError(f"Recipe path escapes the project: {value}")
    return target


def ordered_stages(recipe, names, dependencies):
    stages = recipe["stages"]
    result, visiting = [], set()
    def add(name):
        if name in result:
            return
        if name not in stages:
            raise ValueError(f"Unknown stage: {name}")
        if name in visiting:
            raise ValueError(f"Cyclic stage dependencies at {name}")
        visiting.add(name)
        if dependencies:
            for parent in stages[name].get("depends_on", []):
                add(parent)
        visiting.remove(name)
        result.append(name)
    for name in names:
        add(name)
    return result


def check_structure(recipe):
    errors = []
    stages = recipe["stages"]
    ordered_stages(recipe, list(stages), True)
    count = 0
    for name, stage in stages.items():
        for parent in stage.get("depends_on", []):
            if parent not in stages:
                errors.append(f"{name}: unknown prerequisite stage {parent}")
        for value in stage.get("requires", []):
            local_path(value)
        for step in stage.get("steps", []):
            count += 1
            source = local_path(step["source"])
            if not source.is_file():
                errors.append(f"{name}: missing source {step['source']}")
            for value in step.get("inputs", []) + step.get("outputs", []) + step.get("checks", []):
                local_path(value)
            for value in step.get("path_args", []):
                if not local_path(value).is_file():
                    errors.append(f"{name}: missing configuration {value}")
            if step["engine"] not in {"python", "julia", "wolfram"}:
                errors.append(f"{name}: unsupported engine {step['engine']}")
            if not step.get("outputs") and not step.get("checks"):
                errors.append(f"{name}: step has no declared observable output: {step['source']}")
    available = set(recipe.get("retained_inputs", []))
    for name in ordered_stages(recipe, recipe["paper_pipeline"], True):
        stage = stages[name]
        for value in stage.get("requires", []):
            if value.startswith("numer_out/") and value not in available:
                errors.append(f"{name}: no earlier declared producer for prerequisite {value}")
        for step in stage.get("steps", []):
            for value in step.get("inputs", []):
                if value.startswith("script/") and not local_path(value).is_file():
                    errors.append(f"{name}: missing imported source {value}")
                if value.startswith("numer_out/") and value not in available:
                    errors.append(f"{name}: no earlier declared producer for {value} consumed by {step['source']}")
            available.update(step.get("outputs", []) + step.get("checks", []))
    for value in recipe.get("required_sources", []):
        if not local_path(value).is_file():
            errors.append(f"Missing shared dependency: {value}")
    if errors:
        print("STRUCTURAL CHECK FAILED")
        print("\n".join(errors))
        return 2
    print(f"STRUCTURAL CHECK PASSED: {len(stages)} stages, {count} commands; local sources and recipe paths exist.")
    print("This checks orchestration only; no package initialization, integration, or physics calculation was run.")
    print_notes(recipe)
    return 0


def print_notes(recipe):
    for note in recipe.get("scope_notes", []):
        print("SCOPE NOTE:", note)
    for note in recipe.get("validation_notes", []):
        print("VALIDATION NOTE:", note)


def executable(engine):
    settings = {
        "python": ("BMHV_PYTHON",),
        "julia": ("BMHV_JULIA", "FOURLOOP_JULIA"),
        "wolfram": ("BMHV_WOLFRAM",),
    }
    configured = next((os.environ[k] for k in settings[engine] if os.environ.get(k)), None)
    if engine == "wolfram" and not configured:
        configured = next((shutil.which(name) for name in ("wolfram", "WolframKernel", "math") if shutil.which(name)), None)
    default = sys.executable if engine == "python" else engine
    candidate = configured or default
    if engine == "wolfram" and Path(candidate).stem.lower() == "wolframscript":
        raise ValueError("BMHV_WOLFRAM must point to the Wolfram kernel, not WolframScript; -noinit is required by the retained checks")
    found = shutil.which(candidate)
    if found:
        return found
    if Path(candidate).is_file():
        return str(Path(candidate).resolve())
    raise FileNotFoundError(f"{engine} executable unavailable; set {settings[engine][0]} or add it to PATH")


def command(step):
    engine = step["engine"]
    source = step["source"]
    tool = executable(engine)
    args = [str(x) for x in step.get("args", [])]
    if engine == "python":
        return [tool, "-B", source, *args]
    if engine == "julia":
        project = step.get("project", "script/four_loop_sp_edm")
        return [tool, "--startup-file=no", "--project=" + project, *step.get("runtime_args", []), source, *args]
    return [tool, "-noinit", "-noprompt", "-script", source, *args]


def declared_checks(path):
    if path.suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8-sig"))
    elif path.suffix == ".toml":
        import tomllib
        data = tomllib.loads(path.read_text(encoding="utf-8-sig"))
    else:
        raise ValueError("Checks must be JSON or TOML")
    key = next((k for k in ("AllPassed", "all_passed") if k in data), None)
    checks = data.get("Checks", data.get("checks"))
    if key is None and not (isinstance(checks, dict) and checks):
        raise ValueError("No declared acceptance Boolean or nonempty Checks mapping")
    if key is not None and data[key] is not True:
        raise ValueError(f"{key} is not true")
    if isinstance(checks, dict) and any(value is not True for value in checks.values()):
        raise ValueError("At least one declared Boolean check is not true")


def run_stage(name, stage):
    if stage.get("blocked"):
        raise RuntimeError(f"{name}: {stage['blocked']}")
    missing = [value for value in stage.get("requires", []) if not local_path(value).exists()]
    if missing:
        raise FileNotFoundError(f"{name}: required outputs missing; run prerequisite stages {stage.get('depends_on', [])}:\n" + "\n".join(missing))
    print(f"STAGE {name}: {stage['scope']}", flush=True)
    for step in stage.get("steps", []):
        missing = [value for value in step.get("inputs", []) if not local_path(value).exists()]
        if missing:
            raise FileNotFoundError(f"{step['source']}: missing declared inputs: " + ", ".join(missing))
        outputs = list(dict.fromkeys(step.get("outputs", []) + step.get("checks", [])))
        for value in outputs:
            local_path(value).parent.mkdir(parents=True, exist_ok=True)
        before = {value: local_path(value).stat().st_mtime_ns if local_path(value).exists() else None for value in outputs}
        env = dict(os.environ)
        # Prevent inherited mode selectors from changing the declared recipe.
        for key in ("BMHV_EVAN13_STAGE", "BMHV_EHAT_STAGE", "BMHV_PBLOCK_STAGE", "BMHV_PBLOCK_IBP_STAGE", "BMHV_PBLOCK_IBP_INPUT", "BMHV_RG_INPUT_SCOPE", "BMHV_PBLOCK_AUDIT_SCOPE", "ONE_LOOP_RG_ONLY", "FOURLOOP_PREPARE_ONLY", "FOURLOOP_FAMILY"):
            env.pop(key, None)
        env.update({str(k): str(v) for k, v in step.get("env", {}).items()})
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["PYTHONUTF8"] = "1"
        env["BMHV_PYTHON"] = executable("python")
        env["ONE_LOOP_PYTHON"] = executable("python")
        print("RUN", step["source"], " ".join(map(str, step.get("args", []))), step.get("env", {}), flush=True)
        start = time.monotonic()
        diagnostic = False
        with subprocess.Popen(command(step), cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace") as process:
            for line in process.stdout:
                print(line, end="", flush=True)
                diagnostic |= bool(re.search(r"(?:Get::noopen|Import::nffil|Needs::nocont|Syntax::|Export::noopen|Put::noopen|Failed to open configuration file|No valid password|license.*(?:unavailable|expired|error)|LicenseError)", line))
            code = process.wait()
        if code or diagnostic:
            raise RuntimeError(f"{step['source']} failed (exit {code}, missing-input/syntax diagnostic {diagnostic})")
        for value in outputs:
            path = local_path(value)
            if not path.is_file() or path.stat().st_size == 0:
                raise RuntimeError(f"{step['source']} did not create its declared output: {value}")
            if before[value] is not None and path.stat().st_mtime_ns == before[value]:
                raise RuntimeError(f"{step['source']} left a stale declared output: {value}")
        for value in step.get("checks", []):
            try:
                declared_checks(local_path(value))
            except (ValueError, KeyError) as error:
                raise RuntimeError(f"Check failed in {value}: {error}") from error
        print(f"COMPLETED {step['source']} ({time.monotonic()-start:.1f}s); declared outputs refreshed.", flush=True)
    print(f"STAGE COMPLETE: {name}. Scope: {stage['scope']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    operation = parser.add_mutually_exclusive_group()
    operation.add_argument("--plan", nargs="?", const="all", metavar="STAGE")
    operation.add_argument("--check", action="store_true", help="read-only structural check; no numerical or symbolic work")
    operation.add_argument("--run", metavar="STAGE", help="run a stage, or all paper stages in dependency order")
    parser.add_argument("--with-dependencies", action="store_true", help="rebuild prerequisite stages as well (potentially expensive)")
    args = parser.parse_args()
    recipe = json.loads(RECIPE.read_text(encoding="utf-8"))
    if args.check:
        return check_structure(recipe)
    selected = args.run or args.plan or "all"
    names = recipe["paper_pipeline"] if selected == "all" else [selected]
    order = ordered_stages(recipe, names, selected == "all" or args.with_dependencies)
    if not args.run:
        for name in order:
            stage = recipe["stages"][name]
            print(f"{name}: {stage['scope']}")
            print("  prerequisites:", ", ".join(stage.get("depends_on", [])) or "none")
            for step in stage.get("steps", []):
                print("  ", step["engine"], step["source"], " ".join(map(str, step.get("args", []))), json.dumps(step.get("env", {}), ensure_ascii=False))
        print("Other stages:", ", ".join(name for name in recipe["stages"] if name not in order))
        print_notes(recipe)
        print("Plan only. No outputs were generated. --run STAGE checks existing prerequisites; --with-dependencies rebuilds them.")
        return 0
    if check_structure(recipe):
        return 2
    alternate = os.environ.get("BMHV_OUTPUT_ROOT")
    if alternate and Path(alternate).resolve() != ROOT / "numer_out":
        raise ValueError("This mixed WL/Julia pipeline uses numer_out/; unset an external BMHV_OUTPUT_ROOT. The coefficient runner supports its own output override separately.")
    for name in order:
        run_stage(name, recipe["stages"][name])
    print("Selected recipe finished. The completed stages and their scopes are recorded above.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError) as error:
        print("REPRODUCTION STOPPED:", error, file=sys.stderr)
        raise SystemExit(2)
