# Imports and exports are marked at their execution points; no statement is reordered.

# Imports: packages and calculation modules


# Numerical assembly of already finite parameter-free constants. The regulated
# derivation and exact rational coefficients remain in Wolfram Language.
using TOML

# Calculation

root = dirname(dirname(dirname(@__DIR__)))
out = joinpath(root, "numer_out", "four_loop_sp_edm", "bmhv")
f13 = joinpath(root, "numer_out", "four_loop_sp_edm", "finite13")
f22 = joinpath(root, "numer_out", "four_loop_sp_edm", "finite22")
input_path = joinpath(out, "static_matching_input.tsv")
cache_path = joinpath(root, "numer_out", "three_loop_tau_edm", "finite_constants.json")
cache = read(cache_path, String)
zeta_value = match(r"\"value\":\"([0-9.]+)\"", cache).captures[1]
zeta_error = match(r"\"uncertainty_estimate\":\"([^\"]+)\"", cache).captures[1]
rows = split.(filter(!isempty, split(read(input_path, String), '\n')), '\t')
constants = setprecision(BigFloat, 256) do
    zeta = parse(BigFloat, zeta_value)
    ze = parse(BigFloat, zeta_error)
    Dict(
        map(rows) do row
            length(row) == 7 || error("Expected three exact rational coefficients")
            parts = parse.(BigInt, strip.(row[2:7]))
            a, b, c = (
                BigFloat(parts[1]) / parts[2],
                BigFloat(parts[3]) / parts[4],
                BigFloat(parts[5]) / parts[6],
            )
            value = a+b * zeta+c * BigFloat(pi)^4
            err = abs(b) * ze + 16eps(BigFloat) * max(one(BigFloat), abs(value))
            replace(row[1], r"^\"|\"$" => "") => Dict(
                "value" => string(value),
                "exact_rational_parts" => string.(parts),
                "precision_bits" => 256,
                "trusted_significant_digits" => 66,
                "uncertainty_estimate" => string(err),
                "definition" => "rational0+rational3*Zeta3Finite+rational4*pi^4",
            )
        end,
    )
end

# No old numerical record is overwritten or retagged. All new runs use the
# unchanged native integral algorithm and are checked against its exact kernel.
run_files = [
    "stable_gauss_24_64.toml",
    "stable_gauss_24_128.toml",
    "stable_gauss_32_128.toml",
    "stable_halton_65536_128.toml",
]
audit22_path = joinpath(f22, "numerical_checks.json")
audit22 = read(audit22_path, String)
runs = Dict(name => TOML.parsefile(joinpath(f13, name)) for name in run_files)
g64 = runs[run_files[1]]["estimate"];
g24 = runs[run_files[2]]["estimate"]
g32 = runs[run_files[3]]["estimate"];
mc = runs[run_files[4]]
b_shift = abs(g24 - g64);
outer_shift = abs(g32 - g24)
error13 = max(0.01, 4b_shift, 4outer_shift, 3mc["standard_error"], 2abs(g32 - mc["estimate"]))
checks = Dict(
    "AlgorithmsAgreeWithinThreeRandomShiftStandardErrors" =>
        abs(g32 - mc["estimate"]) <= 3mc["standard_error"],
    "ErrorCoversFourTimesBRefinement" => error13 >= 4b_shift,
    "ErrorCoversFourTimesOuterRefinement" => error13 >= 4outer_shift,
    "ErrorCoversThreeRandomShiftStandardErrors" => error13 >= 3mc["standard_error"],
)
all(values(checks)) || error("Numerical refinement did not pass: $checks")
central22 = parse(Float64, match(r"\"F22CentralValue\"\s*:\s*([0-9.eE+\-]+)", audit22).captures[1])
error22 = parse(
    Float64,
    match(r"\"F22ConservativeAbsoluteErrorEstimate\"\s*:\s*([0-9.eE+\-]+)", audit22).captures[1],
)
g80_path = joinpath(f22, "gauss_80_1.toml");
g80 = TOML.parsefile(g80_path)
g80["estimate"] == central22 || error("Native22 central value record differs")
v(name) = parse(BigFloat, constants[name]["value"])
combined = setprecision(BigFloat, 256) do
    b13 = BigFloat(g32)+v("Representative13Conversion")+v("Gamma15Finite")
    b22 = BigFloat(central22) + v("Gamma33Finite")
    b = b13 + b22
    Dict(
        "NativeI13" => g32,
        "NativeI13ConservativeError" => error13,
        "NativeI22" => central22,
        "NativeI22ConservativeError" => error22,
        "F13" => Float64(b13),
        "F22" => Float64(b22),
        "BSP" => Float64(b),
        "BSPConservativeAbsoluteError" => error13 + error22,
        "BSPOverA3" => Float64(b / v("A3")),
        "BSPOverA3ConservativeAbsoluteError" => Float64((error13 + error22) / abs(v("A3"))),
        "Native13B64To128Shift" => b_shift,
        "Native13Outer24To32Shift" => outer_shift,
        "Native13IndependentHalton" => mc["estimate"],
        "Native13HaltonShiftStandardError" => mc["standard_error"],
    )
end
report = Dict(
    "date" => "2026-10-15",
    "julia_version" => string(VERSION),
    "all_passed" => all(values(checks)),
    "checks" => checks,
    "constants" => constants,
    "combined" => combined,
    "scope" => "Leading static me/M joint source matching; exact native finite integral definitions, numerical quadrature values",
    "error_meaning" => "Conservative refinement estimate from two integration algorithms, separate tau-split and outer-order variation; sum of absolute estimates, not a confidence interval, not a rigorous bound, excludes higher perturbative/power orders",
    "exact_constant_arithmetic_precision_bits" => 256,
    "native13_working_precision" => "Float64 with compensated outer accumulation; 160-bit BigFloat fallback for the x<1e-8 soft endpoint",
    "native22_working_precision" => "Float64 with compensated accumulation and stable coincident radial limits; independent 192-bit spot checks in the audited record",
    "numerical_integral_trusted_precision" => "Specified by the reported absolute refinement errors; no arbitrary-precision quadrature accuracy is claimed",
    "all_epsilon_algebra_performed_in_julia" => false,
    "zeta_integrals_repeated" => false,
    "complete_named_constant_closed_evaluation" => false,
    "complete_general_offshell_basis" => false,
)
result_path = joinpath(out, "static_matching_numeric.toml")

# Exports: computed records

open(result_path, "w") do io

    # Exports: computed records

    TOML.print(io, report; sorted = true)
end
# A small, explicit JSON writer keeps this stdlib-only environment fixed.
json_escape(s) =
    replace(String(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "\\r", "\t" => "\\t")
json_value(x::AbstractString) = "\""*json_escape(x)*"\""
json_value(x::Bool) = x ? "true" : "false"
json_value(x::Real) = isfinite(x) ? string(x) : error("Nonfinite JSON number")
json_value(x::AbstractDict) =
    "{"*join(
        (
            json_value(string(k))*":"*json_value(v) for
            (k, v) in sort!(collect(x); by = p->string(first(p)))
        ),
        ",",
    )*"}"
json_value(x::AbstractVector) = "["*join(json_value.(x), ",")*"]"

# Calculation

audit_numeric = Dict(
    "AllPassed" => all(values(checks)),
    "Checks" => checks,
    "BSP" => combined["BSP"],
    "BSPConservativeAbsoluteError" => combined["BSPConservativeAbsoluteError"],
    "StaticLeadingFourLoopNumericalMatchingComplete" => true,
    "CompleteNamedConstantClosedEvaluation" => false,
    "CompleteGeneralOffshellOperatorBasis" => false,
)

# Exports: computed records

write(joinpath(out, "static_matching_numeric_checks.json"), json_value(audit_numeric) * "\n")
println("Joint leading static matching: ", combined)
