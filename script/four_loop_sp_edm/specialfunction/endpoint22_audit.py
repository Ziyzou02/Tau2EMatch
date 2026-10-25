"""Optional I22 convergence and kernel diagnostics; no provenance acceptance."""

from decimal import Decimal, getcontext
import json
from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "numer_out/four_loop_sp_edm"
SF = BASE / "specialfunction"
OUT = SF / "endpoint22"
getcontext().prec = 80

def read(path):
    text = path.read_text(encoding="utf-8-sig")
    return json.loads(text) if path.suffix == ".json" else tomllib.loads(text)

def run_name(orders, maps):
    return "gauss_53_" + "_".join(map(str, orders)) + "_" + "_".join(maps) + ".toml"

analytic = read(SF / "analytic_checks.json")
old_kernel = read(SF / "kernel_checks_192.toml")
algebra = read(OUT / "algebraic_checks.json")
kernel = read(OUT / "kernel_checks_192.toml")
precision = read(OUT / "precision_checks.toml")
legacy = read(BASE / "finite22/gauss_80_1.toml")
checks = {
    "AnalyticReductionChecksPassed": analytic["AllPassed"] and all(analytic["Checks"].values()),
    "IndependentOriginalMasterChecksPassed": old_kernel["all_passed"] and len(old_kernel["checks"]) == 23,
    "TwelveExactEndpointIdentitiesPassed": algebra["AllPassed"] and len(algebra["Checks"]) == 12 and all(algebra["Checks"].values()),
    "TwentyOne192BitKernelAndMeasureChecksPassed": kernel["all_passed"] and kernel["bits"] == 192 and len(kernel["checks"]) == 21 and all(Decimal(row["scaled_error"]) < Decimal("1e-25") for row in kernel["checks"]),
    "FourArithmeticComparisonsPassed": precision["all_passed"] and precision["reference_bits"] == 192 and len(precision["checks"]) == 4 and all(row["sampled_nodes"] == 144 and Decimal(row["sum_absolute_sampled_differences"]) < Decimal("1e-10") for row in precision["checks"]),
}

# Validation: empirical convergence, with a safety factor and display rounding.
sine2 = ["sine", "sine", "korobov2", "korobov2"]
selected = run_name([128, 128, 48, 96], ["sine", "sine", "korobov3", "korobov3"])
value = Decimal(read(OUT / selected)["estimate"])
reported = Decimal("3.372765")
target = Decimal("0.000010")
fine = [
    run_name([128, 128, 32, 64], ["linear", "linear", "korobov2", "korobov2"]),
    run_name([160, 160, 48, 96], ["linear", "linear", "korobov2", "korobov2"]),
    run_name([96, 96, 32, 64], sine2),
    run_name([128, 128, 32, 64], sine2),
    run_name([128, 64, 32, 64], sine2),
    run_name([64, 128, 32, 64], sine2),
    run_name([96, 96, 48, 96], ["sine"] * 4),
    run_name([64, 64, 32, 64], ["korobov2"] * 4),
]
runs = {name: read(OUT / name) for name in set(fine + [selected])}
deviations = {name: abs(Decimal(runs[name]["estimate"]) - value) for name in fine}
envelope = max(deviations.values())
rounding = abs(reported - value)
margin = 10 * envelope + rounding + Decimal("1e-10")
refinement = abs(Decimal(runs[run_name([96, 96, 32, 64], sine2)]["estimate"])
                 - Decimal(runs[run_name([128, 128, 32, 64], sine2)]["estimate"]))
legacy_change = abs(Decimal(str(legacy["estimate"])) - value)
checks["Mapped96To128ChangeBelowOnePercentOfTarget"] = refinement < target / 100
checks["IndependentFineMapEnvelopeBelowOneTenthOfTarget"] = envelope < target / 10
checks["TenfoldEnvelopeAndRoundingFitRequestedAbsoluteError"] = margin < target
checks["LegacyFiveDimensionalCenterCompatibleAtRequestedScale"] = legacy_change < target

summary = {
    "all_passed": all(checks.values()), "variable": "I22EndpointRefined",
    "definition": "The finite native I22 integral defined by specialfunction/quadrature.jl::kernel22; same normalization and subtraction as the retained analytic reduction",
    "recommended_estimate": str(value), "selected_run": selected,
    "reported_value": str(reported), "conservative_empirical_absolute_error": str(target),
    "error_assigned_to": "reported_value, including rounding",
    "error_meaning": "Empirical quadrature convergence estimate with safety margin; neither a rigorous bound nor a confidence interval; excludes omitted physical corrections",
    "fine_method_deviations": {key: str(item) for key, item in deviations.items()},
    "fine_method_envelope": str(envelope), "safety_factor": 10,
    "sampled_arithmetic_allowance_not_a_bound": "1e-10",
    "safety_margin_plus_rounding": str(margin),
    "mapped_96_to_128_change": str(refinement), "legacy_5d_center_change": str(legacy_change),
    "quadrature_precision_bits": 53, "arithmetic_reference_bits": 192,
    "physical_matching_changed": False, "historical_records_overwritten": False,
}
report = {"all_passed": all(checks.values()), "checks": checks,
          "scope": "Finite I22 endpoint quadrature only; no physical trace, IBP or scheme recalculation",}

# Exports: a separate numerical recommendation; historical acceptances are preserved.
for name, record in [("summary.json", summary), ("checks.json", report)]:
    (OUT / name).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
for name, passed in checks.items():
    print(name, passed)
print("I22 =", reported, "+/-", target, "(empirical absolute convergence estimate)")
if not report["all_passed"]:
    raise SystemExit(1)
