"""Build Group Review indexes from the tracked diagram inventory.

Only groups-data.js and sources-data.js beside this script are updated. Source
and result files are read from the Tau2EMatch project root; calculation code,
review records and bundled Feynman drawings are never written. Requires mpmath
for formatting the fixed analytic reference values; no physics workflow is run.
"""
from __future__ import annotations

import argparse
from datetime import date
import json
import os
from pathlib import Path, PureWindowsPath
import sys
import tempfile

HERE = Path(__file__).resolve().parent
OUTPUTS = frozenset({"groups-data.js", "sources-data.js"})
TEXT = {".wl", ".py", ".jl", ".md", ".toml", ".json", ".txt", ".ps1", ".m",
        ".wls", ".sh", ".cfg", ".yml", ".yaml", ".csv", ".tsv"}
SOURCE_DIRS = ("script", "crosscheck", "numer_out", "ancillary", "figs", "docs")
EXCLUDED_DIRS = frozenset({"__pycache__", "tmp", "cache", "logs", "release", "tests", "node_modules"})
LITERED_SOURCE = "script/three_loop_tau_edm/vendor/rnlg-LiteRed2-f029531/Source"


def result_exists(root, relative):
    """Interpret portable index paths against this review directory on every OS."""
    if not relative:
        return False
    relative = relative.replace("\\", "/")
    if PureWindowsPath(relative).drive or relative.startswith("/"):
        return False
    candidate = (root / relative).resolve()
    return candidate.is_relative_to(root) and candidate.is_file()


def read_data(path, variable):
    """Read the JSON assignment without executing any JavaScript."""
    text = path.read_text(encoding="utf-8-sig").strip()
    prefix = "window." + variable + " = "
    if not text.startswith(prefix):
        raise ValueError(f"Unrecognised {path.name} format; expected {prefix.strip()}")
    return json.loads(text[len(prefix):].removesuffix(";"))


def encode_data(variable, value):
    return ("window." + variable + " = " + json.dumps(value, ensure_ascii=False) + ";\n").encode("utf-8")


def build_from_inventory(inventory, root):
    # Format the fixed reference formulas without running any calculation source.
    try:
        from mpmath import mp, zeta, pi, mpf
    except ImportError as exc:
        raise ValueError("Building the review index requires mpmath (python -m pip install mpmath).") from exc

    mp.dps = 30
    z3 = zeta(3)

    def f(x, n=6):
        return mp.nstr(x, n + 1, min_fixed=-10, max_fixed=10)

    D = inventory
    SETS = {s["id"]: s for s in D["sets"]}
    diag = {}
    for s in D["sets"]:
        for x in s["diagrams"]:
            diag[x["id"]] = {"id": x["id"], "set": s["id"], "setTitle": s["title"], "name": x["name"],
                             "configuration": x["configuration"], "source": x.get("source", s["source"]),
                             "result": x.get("result", ""), "role": "", "command": "", "commandCwd": "crosscheck"}

    def exists(p):
        return result_exists(root, p)

    def ct2_name(cfg):   # file name written by ct2red.py
        t = tuple(tuple(c) if isinstance(c, list) else c for c in cfg)
        return "_".join(str(x) for x in t).replace("'", "").replace(" ", "").replace("(", "").replace(")", "").replace(",", "-")

    # per-diagram roles, result files and commands (run from crosscheck)
    for x in SETS["four13"]["diagrams"]:
        d = diag[x["id"]]; j, perm, place, kind = x["configuration"]
        d["role"] = "bare" if kind == "bare" else "CT1"
        d["result"] = "crosscheck/results/four13/c%03d.json" % x["index"]
        d["command"] = "python -B src/four13.py %d" % x["index"]
    for x in SETS["four22"]["diagrams"]:
        d = diag[x["id"]]
        d["role"] = x["configuration"][0]
        d["result"] = "crosscheck/results/four22/c%03d.json" % x["index"]
        d["command"] = "python -B src/four22.py %d" % x["index"]
    for x in SETS["ct2"]["diagrams"]:
        d = diag[x["id"]]
        d["role"] = "CT2"
        d["result"] = "crosscheck/results/ct2red/%s.json" % ct2_name(x["configuration"])
        d["command"] = "python -B src/ct2red.py results/ct2_configs.pkl"
    STAGE = {"transfer3": "three-loop", "e2": "e2"}
    for d in diag.values():
        if d["set"] == "tau-one-loop":
            d["command"] = "wolframscript -file script/one_loop_tau_edm/diagram_inventory.wl"
            d["commandCwd"] = "."
        elif d["set"] in {"c3-projection", "e3-31", "e3-33"}:
            d["command"] = "python -B script/run_coefficients.py --stage c3"
            d["commandCwd"] = "."
        elif d["set"] == "self-energy":
            d["command"] = "python -B src/test_se.py"
            d["commandCwd"] = "crosscheck/c1_g0_4"
        elif not d["command"]:
            d["command"] = "python -B run.py --stage %s --execute" % STAGE.get(d["set"], "c1")
        d["sourceExists"] = exists(d["source"])
        d["resultExists"] = exists(d["result"])

    def val(label, value, status, source, note=""):
        return {"label": label, "value": value, "status": status, "source": source, "note": note}

    def chk(text, ref=""):
        return {"text": text, "ref": ref, "status": "pending"}

    def pstr(p):
        return "(" + ", ".join("γ" if v == "ext" else str(v) for v in p) + ")"

    # ---------- 1+3 groups: (photon j on X, B-chain order) ----------
    g13 = []
    for j in (1, 2, 3):
        perms = []
        for x in SETS["four13"]["diagrams"]:
            jj, perm, place, kind = x["configuration"]
            if jj == j and perm not in perms:
                perms.append(perm)
        for perm in perms:
            mem = [x["id"] for x in SETS["four13"]["diagrams"] if x["configuration"][0] == j and x["configuration"][1] == perm]
            ct2 = [x["id"] for x in SETS["ct2"]["diagrams"] if x["configuration"][0] == "13"
                   and x["configuration"][1] == j and x["configuration"][2] == perm]
            bs = sorted({diag[c]["configuration"][4] for c in ct2})
            sub = ("CT2 removes the two-loop subgraph with photons %d and %s." % (j, " / ".join(map(str, bs)))) if ct2 \
                else "No CT2 entry: no two-loop subgraph pairs photon %d with a neighbouring electron vertex here." % j
            g13.append({
                "id": "g13-%d-%s" % (j, "".join("x" if v == "ext" else str(v) for v in perm)),
                "title": "photon %d on X · B chain %s" % (j, pstr(perm)),
                "level": "subdivergence-free group", "members": mem + ct2,
                "cancels": "Bare graphs + CT1 = −K[X] remove the one-loop τ-subloop pole. " + sub +
                           " What is left is a local overall pole (possibly 1/ε² or higher; higher poles cancel only in the total). "
                           "Subtracting the group's own overall MS-bar pole leaves a finite, scheme-stamped remainder. "
                           "XG / GX: the subloop X sits on either segment of the single-trace τ loop (tr[X iγ5 X_B] or "
                           "tr[iγ5 X X_B]); both are kept because in BMHV the odd-γ terms leave evanescent pieces.",
                "values": [val("group sum (MS0, BMHV)", "—", "expected",
                               "crosscheck/src/combine4.wl",
                               "Finite after subtracting the group's own overall MS-bar pole. Per-graph result files are not in the package; run the commands below to create them.")],
                "checks": [chk("bare + CT1: no non-local 1/ε (subloop) pole left"),
                           chk("only local poles remain (independent of log μ)"),
                           chk("after CT2: remaining poles are local (independent of log μ)") if ct2 else
                           chk("no two-loop subdivergence expected: confirm the bare + CT1 sum has only local poles"),
                           chk("XG and GX orderings both included with the operator-vertex signs"),
                           chk("members' result files exist and were produced by the listed commands")]})

    # ---------- 2+2 groups: photon pair on bilinear A ----------
    g22 = []
    pairs = []
    for x in SETS["four22"]["diagrams"]:
        k = tuple(sorted(map(str, x["configuration"][1])))
        if k not in pairs:
            pairs.append(k)
    for k in pairs:
        mem = [x["id"] for x in SETS["four22"]["diagrams"] if tuple(sorted(map(str, x["configuration"][1]))) == k]
        ct2 = [x["id"] for x in SETS["ct2"]["diagrams"] if x["configuration"][0] == "22"
               and tuple(sorted(map(str, x["configuration"][1:3]))) == k]
        lab = "{" + ", ".join("γ" if v == "ext" else v for v in k) + "}"
        g22.append({
            "id": "g22-" + "".join("x" if v == "ext" else v for v in k),
            "title": "bilinear A (Γ = 1) carries photons %s" % lab,
            "level": "subdivergence-free group", "members": mem + ct2,
            "cancels": "Single-trace (ST) and double-trace (DT) Wick structures with all photon orderings on both τ loops. " +
                       ("CT2 removes the two-loop subgraph formed by τ loop A and photons %s (ST only)." % lab if ct2 else
                        "No CT2 entry indexed for this photon pair."),
            "values": [val("group sum (MS0, BMHV)", "—", "expected", "crosscheck/src/combine4.wl",
                           "Per-graph result files are not in the package.")],
            "checks": [chk("ST and DT both included with their trace signs"),
                       chk("after CT2: remaining poles are local") if ct2 else chk("only local poles left without CT2"),
                       chk("members' result files exist and were produced by the listed commands")]})

    BSP = mpf("6.10422585897830916272170781801334998191244735821416761985905037361743648302959")
    I13 = mpf("3.244125962391002")
    CONST = mpf(-19775) / 41472 + pi ** 4 / 960 - mpf(11) / 96 * z3
    I22 = BSP - I13 - CONST
    BEV = mpf(-6815) / 41472 + pi ** 4 / 960 - z3 / 24

    tree = {
        "id": "root", "title": "B_SP — four-loop electron EDM from C_SP", "level": "total", "members": [],
        "cancels": "B_SP = I13 + I22 − 19775/41472 + π⁴/960 − (11/96) ζ(3)  (see script/four_loop_sp_edm/bmhv/static_matching.wl). The overall electron-dipole "
                   "pole is removed by the electron-EDM counterterm; the finite evanescent subtraction fixes the scheme.",
        "values": [val("B_SP (production)", "6.104226 ± 0.000021", "packaged", "script/common/matching_constants.toml",
                       "± is a numerical convergence allowance, not a confidence interval."),
                   val("B_SP (independent MS0 assembly)", "—", "expected", "crosscheck/src/combine4.wl",
                       "results/combine4_symbolic.m is not in the package. MS0 is not the production prescription.")],
        "checks": [chk("I13 + I22 + constants reproduces B_SP", "script/four_loop_sp_edm/bmhv/static_matching.wl"),
                   chk("MS0 total agrees with production after the finite scheme conversion",
                       "crosscheck/coverage.md lists this conversion as outside the cross-check"),
                   chk("simple pole only: 1/ε² and higher vanish in the total; the 1/ε coefficient matches the log μ term"),
                   chk("μ dependence: pole terms are log μ independent; finite log μ term matches the RG prediction")],
        "children": [
            {"id": "s13", "title": "1+3 sector · internal photons", "level": "sector", "members": [],
             "cancels": "36 bare graphs + 36 CT1 graphs + 16 CT2 graphs (combine4 groups 13bare, 13ct, CT2_13). "
                        "After all subtractions only a local overall pole remains. Not gauge invariant on its own: the cross-check uses "
                        "Feynman gauge, and photon attachments on the single-trace τ loop move graphs between 1+3, 2+2 and 0+4.",
             "values": [val("I13 (production)", f(I13, 9), "packaged",
                            "numer_out/four_loop_sp_edm/finite13/stable_gauss_24_64.toml",
                            "Gauss–Legendre, order 24 / τ-split 64; read by static_matching_numeric.jl."),
                        val("13bare + 13ct + CT2_13 (MS0)", "—", "expected", "crosscheck/src/combine4.wl",
                            "Not the production I13: the finite conversions differ (coverage.md).")],
             "checks": [chk("sector poles are local (log μ independent)", "combine4.wl prints this"),
                        chk("finite log μ coefficient = −(66 ζ(3) − 29)/24 = %s" % f(-(66 * z3 - 29) / 24), "combine4.wl RG reference"),
                        chk("sum of the 18 group results equals the sector")],
             "children": g13},
            {"id": "s22", "title": "2+2 sector · single and double traces", "level": "sector", "members": [],
             "cancels": "24 single-trace + 24 double-trace graphs + 4 CT2 graphs (combine4 groups 22ST, 22DT, CT2_22). "
                        "Feynman-gauge piece: the gauge-invariant sets are all single-trace graphs together and each double-trace loop separately.",
             "values": [val("I22 (inferred reference)", f(I22, 7), "derived", "script/four_loop_sp_edm/bmhv/static_matching.wl",
                            "Inferred from the displayed B_SP relation and I13 reference above, not an independently evaluated I22 result. Generated production integrals are not bundled."),
                        val("22ST + 22DT + CT2_22 (MS0)", "—", "expected", "crosscheck/src/combine4.wl",
                            "Not the production I22.")],
             "checks": [chk("sector poles are local (log μ independent)", "combine4.wl prints this"),
                        chk("sum of the 6 group results equals the sector")],
             "children": g22},
            {"id": "sext", "title": "1+3 sector · external photon on the τ bubble", "level": "sector", "members": [],
             "cancels": "At leading power the τ bubble attached to the probe photon reduces to a local dipole; analytic.",
             "values": [val("finite part at μ = m_τ", "0", "analytic", "crosscheck/coverage.md"),
                        val("RG reference −T_i", "−(2 ζ(3) − 7/4) = %s" % f(-(2 * z3 - mpf(7) / 4)), "analytic",
                            "crosscheck/src/combine4.wl")],
             "checks": [chk("drawings for this class are not yet enumerated (coverage gap)", "group_review/data/diagrams.json gaps")],
             "children": []},
            {"id": "s0", "title": "Zero-photon τ subloops", "level": "sector", "members": [],
             "cancels": "Cancel against the real-pole-mass counterterm.",
             "values": [val("net contribution", "0", "analytic", "crosscheck/coverage.md")],
             "checks": [chk("drawings for this class are not yet enumerated (coverage gap)")], "children": []},
            {"id": "sconst", "title": "Dimensional-region and evanescent constants", "level": "sector", "members": [],
             "cancels": "Finite terms produced by the scheme: they move between groups when conventions change, "
                        "so they are kept as a separate, stamped item.",
             "values": [val("−19775/41472 + π⁴/960 − (11/96) ζ(3)", f(CONST, 7), "analytic", "script/four_loop_sp_edm/bmhv/static_matching.wl", "Finite matching relation."),
                        val("B_ev = −6815/41472 + π⁴/960 − ζ(3)/24", f(BEV, 7), "analytic", "crosscheck/coverage.md",
                            "Production evanescent assembly.")],
             "checks": [chk("evanescent basis and finite-subtraction coefficients match the stamp")], "children": []},
        ]}

    sup = []
    def sup_node(nid, title, sets, cancels, values, checks):
        mem = [x["id"] for s in sets for x in SETS[s]["diagrams"]]
        kids = [{"id": nid + "-" + s, "title": SETS[s]["title"], "level": "set", "members": [x["id"] for x in SETS[s]["diagrams"]],
                 "cancels": SETS[s]["scope"], "values": [], "checks": [chk("set complete: %d of %d configurations" % (SETS[s]["count"], SETS[s]["expected"]))],
                 "children": []} for s in sets] if len(sets) > 1 else []
        sup.append({"id": nid, "title": title, "level": "input", "members": mem if len(sets) == 1 else [],
                    "cancels": cancels, "values": values, "checks": checks, "children": kids})

    sup_node("t3", "Three-loop local dipole transfer (d_τ → d_e)", ["transfer3"],
             "The d_τ insertion term of δd_e; IR finite as m_e/m_τ → 0.",
             [val("finite coefficient 19 ζ(3)/4 − 71/24", f(19 * z3 / 4 - mpf(71) / 24, 7), "analytic",
                  "crosscheck/coverage.md", "Compare numer_out/three_loop_tau_edm/analytic_result.wl with results/transfer3_combined.m.")],
             [chk("finite coefficient reproduced"), chk("poles and non-dipole projections as printed by check3.wl")])
    sup_node("e2", "E2 internal-dipole projection", ["e2"], "Three-loop E2 insertion at leading static power.",
             [val("finite part", "0", "analytic", "crosscheck/coverage.md")],
             [chk("finite part zero"), chk("positive-ε coefficients match e2_result.wl")])
    sup_node("c1", "Auxiliary bare-coordinate coefficients c1, c3",
             ["e1-three", "e1_tta-classA-1L", "e1_tta-classA-2L", "e1_tta-classB-1L", "e1_tta-classB-2L",
              "e1_ttee-diagrams-1L", "e1_ttee-diagrams-2L", "oed_two-classX-1L", "oed_two-classX-2L", "oed_two-classW-1L",
              "oed_two-classW-2L", "e3-31", "e3-33", "c3-projection", "self-energy"],
             "Electron-dipole zero conditions fix auxiliary bare-coordinate coefficients c_i. These are distinct from the manuscript finite-subtraction coefficients b_i. Their projection and mixing ingredients alone do not establish the complete finite conversion of the four-loop source amplitude (crosscheck/coverage.md).",
             [val("c1_2 (c1 at NLO) = (66960 ζ(3) + 3836)/8835", f((66960 * z3 + 3836) / 8835, 7), "analytic", "crosscheck/coverage.md"),
              val("k11", "19/54", "analytic", "crosscheck/coverage.md"),
              val("K", "8/3", "analytic", "crosscheck/coverage.md"),
              val("r1 = 23/9 + 48 ζ(3)", f(mpf(23) / 9 + 48 * z3, 7), "analytic", "crosscheck/coverage.md"),
              val("u1", "−12/155", "analytic", "crosscheck/coverage.md"),
              val("E33 finite projection", "0", "analytic", "crosscheck/coverage.md")],
             [chk("gauge check: pole coefficients equal at FL2_XI = 0 and 1", "run.py --stage c1-gauge"),
              chk("scheme inputs (u3 = 0, further admixtures = 0) are stated, not derived", "coverage.md")])
    sup_node("t1", "One-loop timelike τ current", ["tau-one-loop"], "Source of F3(s) for e⁺e⁻ → τ⁺τ⁻.",
             [], [chk("27 inventory terms complete")])
    tree_inputs = {"id": "inputs", "title": "Lower-loop inputs", "level": "inputs", "members": [], "cancels":
                   "Calculations that feed the four-loop scheme and the phenomenology.", "values": [], "checks": [], "children": sup}

    stamp = ["BMHV γ5", "Feynman gauge (cross-check)", "MS-bar UV poles, finite evanescent subtraction (crosscheck/coverage.md)",
             "pole masses, real-pole-mass counterterm", "μ = m_τ", "normalisation e m_e C_SP (α/π)³ / (8π²)",
             "leading power in m_e/m_τ, linear in the external photon momentum"]
    out = {"package": "Tau2EMatch", "stamp": stamp, "tree": [tree, tree_inputs], "diagrams": diag,
           "gaps": D["gaps"], "built": date.today().isoformat()}
    return out


def source_snapshot(root):
    """Read project sources and existing text results, excluding local internals.

    A whitelist of project directories prevents copying review records, repository
    history, release archives and font caches into the browser's source snapshot.
    Locally installed LiteRed sources are never embedded or redistributed.
    """
    sources = {}
    root = Path(root).resolve()

    def add(path):
        if path.is_symlink() or path.suffix.lower() not in TEXT:
            return
        if path.is_file() and path.resolve().is_relative_to(root):
            sources[path.relative_to(root).as_posix()] = path.read_text(encoding="utf-8", errors="replace")

    for name in ("README.md", "CITATION.cff"):
        path = root / name
        if path.is_file():
            sources[name] = path.read_text(encoding="utf-8", errors="replace")
    for name in SOURCE_DIRS:
        base = root / name
        if not base.is_dir() or base.is_symlink():
            continue
        for directory, dirs, files in os.walk(base, followlinks=False):
            parent = Path(directory)
            dirs[:] = sorted(d for d in dirs if d not in EXCLUDED_DIRS and not d.startswith(".")
                             and not (parent / d).is_symlink()
                             and (parent / d).relative_to(root).as_posix() != LITERED_SOURCE)
            for name in sorted(files):
                if not name.startswith("."):
                    add(parent / name)
    return sources


def write_display_files(root, payloads):
    """Preflight and stage every output, then replace each display file atomically."""
    for name in payloads:
        if name not in OUTPUTS:
            raise ValueError(f"Not an allowed display output: {name}")
        target = root / name
        if target.is_symlink() or target.resolve() != target or (target.exists() and not target.is_file()):
            raise ValueError(f"Output must be a regular file: {target}")
    staged = []
    try:
        for name, data in payloads.items():
            fd, temporary = tempfile.mkstemp(prefix=".build-groups-", suffix=".tmp", dir=root)
            staged.append((Path(temporary), root / name))
            with os.fdopen(fd, "wb") as stream:
                stream.write(data)
                stream.flush()
                os.fsync(stream.fileno())
        for temporary, target in staged:
            os.replace(temporary, target)
    finally:
        for temporary, _ in staged:
            temporary.unlink(missing_ok=True)


def refresh(root=HERE, project_root=None):
    root = Path(root).resolve()
    project_root = Path(project_root).resolve() if project_root is not None else root.parent
    with (root / "data" / "diagrams.json").open(encoding="utf-8-sig") as stream:
        groups = build_from_inventory(json.load(stream), project_root)
    sources = source_snapshot(project_root)
    payloads = {
        "groups-data.js": encode_data("GROUPS", groups),
        "sources-data.js": encode_data("SOURCES", sources),
    }
    write_display_files(root, payloads)
    missing_sources = sorted({d["source"] for d in groups["diagrams"].values() if not d["sourceExists"]})
    print("Updated " + ", ".join(sorted(payloads)) +
          f" | local results present: {sum(d['resultExists'] for d in groups['diagrams'].values())}" +
          f" | embedded sources: {len(sources)}")
    if missing_sources:
        print("Missing source references: " + ", ".join(missing_sources), file=sys.stderr)
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    try:
        refresh()
    except (OSError, ValueError, KeyError, TypeError, AttributeError, IndexError) as exc:
        print(f"Index refresh failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
