"""Numerical check of parameter kernels exported by Wolfram Language.

No symbolic numerator derivation is performed here. Install mpmath==1.3.0
in a project environment, or pass --mpmath-path for a temporary installation.
The scalar PV comparison is read from the independently evaluated analytic
Package-X export; no target values are used to modify the kernels.
"""

# Imports

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys



# Functions

def main() -> int:
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=root / "numer_out/one_loop_tau_edm/qed_finite_check_input.json")
    parser.add_argument("--analytic-scalars", type=Path, default=root / "numer_out/one_loop_tau_edm/qed_analytic_scalar_point.json")
    parser.add_argument("--output", type=Path, default=root / "numer_out/one_loop_tau_edm/finite_crosscheck.json")
    parser.add_argument("--mpmath-path", type=Path)
    args = parser.parse_args()
    if args.mpmath_path:
        sys.path.insert(0, str(args.mpmath_path.resolve()))
    import mpmath as mp

    source = json.loads(args.input.read_text(encoding="utf-8"))
    scalar_source = json.loads(args.analytic_scalars.read_text(encoding="utf-8"))
    rational_kernels = {
        key: {
            label: [[Fraction(value) for value in row] for row in array]
            for label, array in source[key].items()
        }
        for key in ("K0", "K20", "K21")
    }
    rational_pv = {
        label: {name: Fraction(value) for name, value in values.items()}
        for label, values in source["PVCoefficients"].items()
    }
    labels = tuple(source["K0"])

    def exact(value: Fraction):
        return mp.mpf(value.numerator) / value.denominator

    def polynomial(array, x, y):
        # Mathematica CoefficientList[..., {x,y}]: row x power, column y power.
        return mp.fsum(exact(coefficient) * x**i * y**j
                       for i, row in enumerate(array)
                       for j, coefficient in enumerate(row) if coefficient)

    def delta(x, y):
        return (x + y)**2 + x*y + 1 - x - y

    def finite_kernel(label, x, y):
        denominator = delta(x, y)
        k0 = polynomial(rational_kernels["K0"][label], x, y)
        k20 = polynomial(rational_kernels["K20"][label], x, y)
        k21 = polynomial(rational_kernels["K21"][label], x, y)
        return -k0/denominator + k20*(-1-2*mp.log(denominator/4)) + 2*k21

    def mapped_integral(function, mapping, dps):
        with mp.workdps(dps):
            if mapping == "cartesian_triangle":
                # x=u, y=(1-u)v, dx dy=(1-u)du dv.
                mapped = lambda u, v: (1-u) * function(u, (1-u)*v)
            elif mapping == "radial_triangle":
                # x=u v, y=u(1-v), dx dy=u du dv.
                mapped = lambda u, v: u * function(u*v, u*(1-v))
            else:
                raise ValueError(mapping)
            result, error = mp.quad(
                lambda u: mp.quad(lambda v: mapped(u, v), [0, 1],
                                  method="gauss-legendre", maxdegree=7),
                [0, 1], method="gauss-legendre", maxdegree=7, error=True)
            return result, error

    records = []
    numeric = {}
    for dps in (40, 60):
        for mapping in ("cartesian_triangle", "radial_triangle"):
            for label in labels:
                value, error = mapped_integral(lambda x, y: finite_kernel(label, x, y), mapping, dps)
                numeric[(label, mapping, dps)] = value
                records.append({
                    "diagram": label, "mapping": mapping, "working_decimal_digits": dps,
                    "integral": mp.nstr(value, dps), "outer_quadrature_error_estimate": mp.nstr(error, dps),
                })
                print(f"{label} {mapping} dps={dps}: {mp.nstr(value, 22)}", flush=True)

    with mp.workdps(75):
        scalars = {name: mp.mpf(value) for name, value in scalar_source["FiniteScalarPV"].items()}
        scalar_elementary_checks = {
            "bOS": mp.log(4)+2-mp.pi/mp.sqrt(3),
            "bPair": mp.log(4)+2-mp.sqrt(5)*mp.log((mp.sqrt(5)+1)/(mp.sqrt(5)-1)),
        }
        scalar_residuals = {name: scalars[name]-value for name, value in scalar_elementary_checks.items()}
        # C0 sign and scalar denominator are an additional numerical check of
        # the independent analytic Package-X C0, using the second triangle map.
        c_numeric, c_error = mapped_integral(lambda x, y: -1/delta(x, y), "radial_triangle", 60)
        c_residual = c_numeric-scalars["cTriangle"]
        comparisons = []
        for label in labels:
            coefficients = rational_pv[label]
            pv_value = exact(coefficients["Constant"]) + mp.fsum(
                exact(coefficients[name])*scalars[name] for name in ("bOS", "bPair", "cTriangle"))
            high_a = numeric[(label, "cartesian_triangle", 60)]
            high_b = numeric[(label, "radial_triangle", 60)]
            convergence_a = abs(high_a-numeric[(label, "cartesian_triangle", 40)])
            convergence_b = abs(high_b-numeric[(label, "radial_triangle", 40)])
            map_residual = abs(high_a-high_b)
            analytic_residual = abs(high_a-pv_value)
            maximum_residual = max(convergence_a, convergence_b, map_residual, analytic_residual)
            comparisons.append({
                "diagram": label, "analytic_PV_value": mp.nstr(pv_value, 70),
                "numerical_value": mp.nstr(high_a, 60),
                "precision_convergence_cartesian": mp.nstr(convergence_a, 65),
                "precision_convergence_radial": mp.nstr(convergence_b, 65),
                "independent_map_difference": mp.nstr(map_residual, 65),
                "analytic_PV_residual": mp.nstr(analytic_residual, 65),
                "passed_30_digit_absolute_tolerance": maximum_residual < mp.mpf("1e-30"),
            })
        scalar_checks_pass = (all(abs(value) < mp.mpf("1e-65") for value in scalar_residuals.values())
                              and abs(c_residual) < mp.mpf("1e-50"))
        all_passed = scalar_checks_pass and all(item["passed_30_digit_absolute_tolerance"] for item in comparisons)
        result = {
            "Scope": "Independent numerical check only of exact parameter kernels exported by Wolfram Language; no symbolic Python derivation",
            "Point": source["Point"], "Measure": source["Measure"],
            "PolynomialOrdering": "CoefficientList[polynomial,{x,y}]; row x power, column y power",
            "ExactInputParsing": "Fraction parses rational strings before arbitrary-precision conversion; no binary floating-point inputs",
            "PythonVersion": sys.version, "PythonExecutable": sys.executable, "MpmathVersion": mp.__version__,
            "WorkingDecimalDigits": [40, 60], "AnalyticScalarReferenceDecimalDigits": scalar_source["AnalyticFunctionPrecision"],
            "Quadrature": "Nested mpmath Gauss-Legendre on a unit square, maxdegree=7",
            "IntegrationMaps": {
                "cartesian_triangle": "x=u; y=(1-u)v; Jacobian=1-u",
                "radial_triangle": "x=uv; y=u(1-v); Jacobian=u",
            },
            "ErrorAssessment": "Outer adaptive estimate is recorded; full numerical error assessed by 40/60 digit convergence and two maps, then independently compared to analytic scalar PV values",
            "TrustedDecimalDigits": 30,
            "AnalyticScalarElementaryResiduals": {name: mp.nstr(value, 70) for name, value in scalar_residuals.items()},
            "C0Numerical": mp.nstr(c_numeric, 60), "C0AnalyticResidual": mp.nstr(c_residual, 70),
            "C0OuterErrorEstimate": mp.nstr(c_error, 65), "ScalarChecksPassed": scalar_checks_pass,
            "Runs": records, "Comparisons": comparisons, "AllPassed": all_passed,
        }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # Exports: finite-kernel comparison and precision audit.
    args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(f"FINITE_CROSSCHECK_ALL_PASSED={all_passed}", flush=True)
    return 0 if all_passed else 1



# Entry point

if __name__ == "__main__":
    raise SystemExit(main())
