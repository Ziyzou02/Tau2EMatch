"""Portable process helpers for the calculation sources under script/."""

# Imports

from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from typing import Iterable


# Configuration

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_ROOT = PROJECT_ROOT / "script"


# Functions

def work_root() -> Path:
    value = os.environ.get("BMHV_OUTPUT_ROOT")
    root = Path(value).expanduser().resolve() if value else PROJECT_ROOT / "numer_out"
    root.mkdir(parents=True, exist_ok=True)
    return root


def process_environment(extra: dict[str, str] | None = None) -> dict[str, str]:
    env = dict(os.environ)
    dependencies = SCRIPT_ROOT / ".deps"
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = str(dependencies) + (os.pathsep + existing if existing else "")
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONUTF8"] = "1"
    env["PYTHONUNBUFFERED"] = "1"
    env["BMHV_OUTPUT_ROOT"] = str(work_root())
    if extra:
        env.update(extra)
    return env


def find_wolfram() -> str:
    configured = os.environ.get("BMHV_WOLFRAM")
    if configured:
        target = shutil.which(configured) or configured
        if not Path(target).is_file():
            raise FileNotFoundError(f"BMHV_WOLFRAM does not name an executable: {configured}")
        return str(target)
    candidates = [
        shutil.which("wolfram"),
        shutil.which("WolframKernel"),
        shutil.which("math"),
    ]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return str(candidate)
    raise FileNotFoundError("Set BMHV_WOLFRAM to the Wolfram command-line kernel executable.")


def run_command(
    command: Iterable[str | Path],
    *,
    cwd: Path | None = None,
    extra_env: dict[str, str] | None = None,
    log: Path | None = None,
) -> int:
    args = [str(item) for item in command]
    directory = cwd or PROJECT_ROOT
    print("Running:", subprocess.list2cmdline(args), flush=True)
    start = time.monotonic()
    handle = None
    if log:
        log.parent.mkdir(parents=True, exist_ok=True)
        handle = log.open("w", encoding="utf-8")
        handle.write(
            json.dumps({"command": args, "cwd": str(directory)}, ensure_ascii=False) + "\n"
        )
    try:
        with subprocess.Popen(
            args,
            cwd=directory,
            env=process_environment(extra_env),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
        ) as child:
            assert child.stdout is not None
            for line in child.stdout:
                print(line, end="", flush=True)
                if handle:
                    handle.write(line)
                    handle.flush()
            code = child.wait()
        print(f"Exit {code}; elapsed {time.monotonic() - start:.1f}s", flush=True)
        if handle:
            handle.write(f"\nexit={code}; elapsed={time.monotonic() - start:.3f}s\n")
        return code
    finally:
        if handle:
            handle.close()


def run_wolfram(
    source: Path,
    *,
    extra_env: dict[str, str] | None = None,
    log: Path | None = None,
) -> int:
    # -run also works with the Windows console kernel. Each calculation must
    # Exit[nonzero] on an unmet mathematical condition; the final Exit closes
    # kernels whose entry file only exports expressions.
    literal = json.dumps(source.resolve().as_posix(), ensure_ascii=False)
    expression = f"Get[{literal}]; Exit[0];"
    return run_command(
        [find_wolfram(), "-noinit", "-noprompt", "-run", expression],
        extra_env=extra_env,
        log=log,
    )


def python_command(source: Path, *arguments: str) -> list[str]:
    executable = os.environ.get("BMHV_PYTHON", sys.executable)
    return [executable, "-B", str(source), *arguments]
