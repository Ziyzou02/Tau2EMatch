"""Optional numerical diagnostics of the finite assembly; no provenance acceptance."""

from decimal import Decimal, localcontext
import json
from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "numer_out/four_loop_sp_edm"
OUTPUT = BASE / "specialfunction/matching"

def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def read_toml(path):
    return tomllib.loads(path.read_text(encoding="utf-8-sig"))

result = read_toml(OUTPUT / "result.toml")
endpoint_dir = BASE / "specialfunction/endpoint13"
endpoint = read_toml(endpoint_dir / "summary.toml")
run13 = read_toml(endpoint_dir / "periodized_53_96_32_64_korobov3_0p1_28.toml")
endpoint22_dir = BASE / "specialfunction/endpoint22"
endpoint22 = read_json(endpoint22_dir / "summary.json")
run22 = read_toml(endpoint22_dir / endpoint22["selected_run"])
checks = {
    "SelectedI13MatchesRefinementSummary": run13["estimate"] == endpoint["recommended_exploratory_estimate"],
    "SelectedI22MatchesRefinementSummary": run22["estimate"] == endpoint22["recommended_estimate"],
}
with localcontext() as context:
    context.prec = 100
    number = lambda key: Decimal(result[key])
    same_number = lambda a, b: abs(Decimal(a) - Decimal(b)) <= number("finite_arithmetic_error")
    total_error = number("BSP_convergence_error") + number("finite_arithmetic_error")
    checks["SelectedIntegralValuesUsed"] = same_number(result["integral13"], run13["estimate"]) and same_number(result["integral22"], str(run22["estimate"]))
    recenter22 = abs(Decimal(run22["estimate"]) - Decimal(endpoint22["reported_value"]))
    checks["I22ErrorRecenteredFromItsReportedValue"] = same_number(result["integral22_reported_center"], endpoint22["reported_value"]) and same_number(result["integral22_reported_absolute_error"], endpoint22["conservative_empirical_absolute_error"]) and same_number(result["integral22_recentring_allowance"], recenter22)
    checks["IntegralErrorsPropagatedAsAbsoluteSum"] = same_number(result["integral13_convergence_error"], endpoint["conservative_empirical_absolute_error"]) and same_number(result["integral22_convergence_error"], Decimal(endpoint22["conservative_empirical_absolute_error"]) + recenter22) and same_number(result["BSP_convergence_error"], number("integral13_convergence_error") + number("integral22_convergence_error"))
    checks["FinitePartsCombinedOnce"] = abs(number("BSP") - number("integral13") - number("integral22") - number("finite_offset")) < Decimal("1e-70")
    checks["ReportedUncertaintyCoversConvergenceAndRounding"] = abs(number("BSP") - number("reported_BSP")) + total_error <= number("reported_BSP_absolute_error")
    checks["ReportedCancellationRatioIsRoundedCentralValue"] = abs(number("BSP_over_A3") - number("reported_BSP_over_A3")) < Decimal("0.0000005")

report = {
    "all_passed": all(checks.values()),
    "checks": checks,
    "scope": "Optional finite arithmetic and uncertainty diagnostics; no provenance acceptance or new integration",
}
(OUTPUT / "checks.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
for name, passed in checks.items():
    print(name, passed)
if not report["all_passed"]:
    raise SystemExit(1)
