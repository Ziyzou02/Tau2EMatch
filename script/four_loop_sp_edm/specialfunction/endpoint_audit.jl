# Imports and exports are marked at their execution points; no statement is reordered.

# Imports: packages and calculation modules


# Optional convergence and arithmetic diagnostics for endpoint quadrature.
using TOML
setprecision(BigFloat, 256)

# Calculation

const ER = normpath(joinpath(@__DIR__, "..", "..", ".."))
const EO = joinpath(ER, "numer_out", "four_loop_sp_edm", "specialfunction", "endpoint13")
readrun(f) = TOML.parsefile(joinpath(EO, f * ".toml"))
val(f) = parse(BigFloat, readrun(f)["estimate"])
const K24 = "periodized_53_24_32_48_korobov3_0p1_28"
const K48 = "periodized_53_48_48_48_korobov3_0p1_28"
const K96 = "periodized_53_96_32_64_korobov3_0p1_28"
const DE24 = "periodized_53_24_32_24_de_0p1_28"
const DE48 = "periodized_53_48_32_24_de_0p1_28"
const MP128 = "periodized_128_8_8_12_korobov3_0p1_28"
const MP53 = "periodized_53_8_8_12_korobov3_0p1_28"

files = filter(f->endswith(f, ".toml") && f != "summary.toml", readdir(EO))
runs = Dict(f => TOML.parsefile(joinpath(EO, f)) for f in files)
transform = read(joinpath(EO, "transformation_checks.json"), String)
checks = Dict(
    "EightExactMapIdentities" => occursin(r"\"AllPassed\"\s*:\s*true", transform),
    "DoubleExponentialMeasureAndLogChecks" => readrun("checks_53")["all_passed"],
    "KorobovMeasureAndOldKernelChecks" => readrun("periodized_checks_53")["all_passed"],
)

arithmetic = abs(val(MP128) - val(MP53))
mapdiff = abs(val(K48) - val(DE48))
cutdiff = abs(val(K24) - val("periodized_53_24_32_48_korobov3_0p1_32"))
stepdiff = abs(val(DE24) - val("periodized_53_24_32_24_de_0p05_28"))
outerdiff = abs(val(K96) - val(K48))
checks["FixedGrid128bitIntegralAgreesWithFloat64"] = arithmetic < big"1e-8"
checks["TwoIndependentTauEndpointMapsAgreeAtOuter48"] = mapdiff < big"1e-6"
checks["EndpointCutoff28To32Stable"] = cutdiff < big"1e-7"
checks["BothDEMeshesHalvedStableAtOuter24"] = stepdiff < big"1e-7"
checks["Outer48To96InsideExploratoryError"] = outerdiff < big"1e-5"

s53 = readrun("scan_53")["rows"];
s192 = readrun("scan_192")["rows"]
scanres = maximum(
    abs(parse(BigFloat, a["value"]) - parse(BigFloat, b["value"])) /
    max(big"1", abs(parse(BigFloat, b["value"]))) for (a, b) in zip(s53, s192)
)
checks["CornerSamples192bitArithmeticCrosscheck"] = scanres < big"1e-10"

record = Dict(
    "all_passed" => all(values(checks)),
    "checks" => checks,
    "recommended_exploratory_estimate" => readrun(K96)["estimate"],
    "conservative_empirical_absolute_error" => "0.00001",
    "error_type" => "Empirical convergence allowance from outer grids, two endpoint maps, DE mesh/cutoff changes and arithmetic checks. Not a rigorous bound or statistical confidence interval.",
    "arithmetic_53_to_128_absolute_change" => string(arithmetic),
    "corner_53_to_192_max_scaled_change" => string(scanres),
    "outer48_Korobov_vs_DE_change" => string(mapdiff),
    "B_cutoff28_to_32_change" => string(cutdiff),
    "DE_mesh_0p1_to_0p05_change" => string(stepdiff),
    "outer48_to_96_change" => string(outerdiff),
    "rigorous_global_error_bound" => false,
    "global_1e_minus6_accuracy_verified" => false,
    "native_I22_recomputed" => false,
    "not_implemented" =>
        ["Automated sector decomposition", "pySecDec integration", "QMC lattice rules"],
    "panel_scan_status" => "Fixed 12-level geometric panels underresolve an extreme corner; retained as a negative diagnostic, not used for the final estimate.",
    "high_precision_runtime_flags" => "Completed full128-bit and scan192 runs used -O0 --inline=no. Earlier -O1 attempts were stopped without output and are not completed runs.",
)

# Exports: computed records

open(joinpath(EO, "summary.toml"), "w") do io

    # Exports: computed records

    TOML.print(io, record)
end
println(
    "ALL_PASSED=",
    record["all_passed"],
    "; I13=",
    record["recommended_exploratory_estimate"],
    " +/- 0.00001 (empirical)",
)
for (k, v) in checks
    println(k, "=", v)
end
record["all_passed"] || error("Endpoint experiment audit failed")
