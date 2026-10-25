# Imports: finite numerical records and exact coefficients exported by Mathematica.
# This entry assembles cached integrals; it does not rerun traces or quadrature.
using TOML

root = normpath(joinpath(@__DIR__, "..", "..", ".."))
result_dir = joinpath(root, "numer_out", "four_loop_sp_edm", "specialfunction", "matching")
presentation = TOML.parsefile(joinpath(root, "script", "common", "matching_constants.toml"))
paths = Dict(
    "endpoint_summary" => "numer_out/four_loop_sp_edm/specialfunction/endpoint13/summary.toml",
    "integral13" => "numer_out/four_loop_sp_edm/specialfunction/endpoint13/periodized_53_96_32_64_korobov3_0p1_28.toml",
    "summary22" => "numer_out/four_loop_sp_edm/specialfunction/endpoint22/summary.json",
    "integral22" => "numer_out/four_loop_sp_edm/specialfunction/endpoint22/gauss_53_128_128_48_96_sine_sine_korobov3_korobov3.toml",
    "coefficients" => "numer_out/four_loop_sp_edm/bmhv/static_matching_input.tsv",
    "zeta_cache" => "numer_out/three_loop_tau_edm/finite_constants.json",
)
read_text(name) = read(joinpath(root, paths[name]), String)

summary13 = TOML.parse(read_text("endpoint_summary"))
summary22 = read_text("summary22")
run13 = TOML.parse(read_text("integral13"))
run22 = TOML.parse(read_text("integral22"))
zeta_cache = read_text("zeta_cache")
rows = split.(filter(!isempty, split(read_text("coefficients"), '\n')), '\t')
json_string(text, key) = match(Regex("\"" * key * "\"\\s*:\\s*\"([^\"]+)\""), text).captures[1]

# Calculation: only parameter-independent finite arithmetic is performed here.
report = setprecision(BigFloat, 256) do
    zeta = parse(BigFloat, match(r"\"value\"\s*:\s*\"([^\"]+)\"", zeta_cache).captures[1])
    zeta_error = parse(BigFloat, match(r"\"uncertainty_estimate\"\s*:\s*\"([^\"]+)\"", zeta_cache).captures[1])
    coefficients = Dict(
        replace(strip(row[1]), "\"" => "") => parse.(BigInt, strip.(row[2:7])) for row in rows
    )
    value(name) = let parts = coefficients[name]
        BigFloat(parts[1] // parts[2]) + BigFloat(parts[3] // parts[4]) * zeta +
        BigFloat(parts[5] // parts[6]) * BigFloat(pi)^4
    end
    i13 = parse(BigFloat, run13["estimate"])
    i22 = parse(BigFloat, string(run22["estimate"]))
    error13 = parse(BigFloat, summary13["conservative_empirical_absolute_error"])
    center22 = parse(BigFloat, json_string(summary22, "reported_value"))
    reported_error22 = parse(BigFloat, json_string(summary22, "conservative_empirical_absolute_error"))
    # The I22 allowance is assigned to its displayed center; recenter it first.
    shift22 = abs(i22 - center22)
    error22 = reported_error22 + shift22
    offset = value("TotalFiniteOffset")
    offset_error = abs(BigFloat(coefficients["TotalFiniteOffset"][3] // coefficients["TotalFiniteOffset"][4])) * zeta_error
    finite = i13 + i22 + offset
    arithmetic_error = offset_error + 32eps(BigFloat) * max(one(BigFloat), abs(finite))
    Dict(
        "scope" => "Refined numerical assembly of the existing leading static matching; no new symbolic derivation or numerical integration",
        "definition" => "B_SP=I13+I22-19775/41472+pi^4/960-11*zeta(3)/96",
        "integral13" => string(i13),
        "integral22" => string(i22),
        "integral13_convergence_error" => string(error13),
        "integral22_convergence_error" => string(error22),
        "integral22_reported_center" => string(center22),
        "integral22_reported_absolute_error" => string(reported_error22),
        "integral22_recentring_allowance" => string(shift22),
        "finite_offset" => string(offset),
        "BSP" => string(finite),
        "BSP_convergence_error" => string(error13 + error22),
        "finite_arithmetic_error" => string(arithmetic_error),
        "BSP_over_A3" => string(finite / value("A3")),
        "reported_BSP" => presentation["reported_BSP"],
        "reported_BSP_absolute_error" => presentation["BSP_absolute_error"],
        "reported_BSP_over_A3" => "2.218559",
        "exact_coefficients" => Dict(k => string.(v) for (k, v) in coefficients),
        "working_precision_bits" => 256,
        "precision_scope" => "256 bits applies to finite arithmetic; integral accuracy is limited by the inherited quadrature errors",
        "error_meaning" => "Sum of empirical absolute convergence estimates; not a confidence interval or rigorous bound, and excludes omitted perturbative and power corrections",
        "physical_input_dependence" => "None: leading static me/M prefactors and explicit scale logarithms have been extracted, all loop momenta are measured in units of the tau pole mass, and dimensional poles have been subtracted",
        "integrations_repeated" => false,
        "symbolic_matching_changed" => false,
        "julia_version" => string(VERSION),
    )
end

# Exports: a separate refined result; the historical physical acceptance is preserved.
mkpath(result_dir)
open(joinpath(result_dir, "result.toml"), "w") do io
    TOML.print(io, report; sorted = true)
end
println("B_SP = ", report["BSP"], "; empirical convergence error = ", report["BSP_convergence_error"])
println("Reported: ", report["reported_BSP"], " +/- ", report["reported_BSP_absolute_error"])
