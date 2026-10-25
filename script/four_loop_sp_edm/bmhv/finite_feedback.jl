# Imports and exports are marked at their execution points; no statement is reordered.

# Imports: packages and calculation modules


# Cache already finite, parameter-free BMHV feedback coefficients.
# Rational coefficients are exported by WL; zeta3 comes from the existing
# two-independent-integral cache.
using TOML

# Calculation

root = dirname(dirname(dirname(@__DIR__)))
out = joinpath(root, "numer_out", "four_loop_sp_edm", "bmhv")
input_path = joinpath(out, "finite_feedback_input.tsv")
constant_path = joinpath(root, "numer_out", "three_loop_tau_edm", "finite_constants.json")
cache = read(constant_path, String)
zeta_value = match(r"\"value\":\"([0-9.]+)\"", cache).captures[1]
zeta_error = match(r"\"uncertainty_estimate\":\"([^\"]+)\"", cache).captures[1]
rows = split.(filter(!isempty, split(read(input_path, String), '\n')), '\t')
records = setprecision(BigFloat, 256) do
    zeta = parse(BigFloat, zeta_value)
    error_zeta = parse(BigFloat, zeta_error)
    map(rows) do row
        length(row) == 5 || error("Expected label and four exact integer coefficients")
        parts = parse.(BigInt, strip.(row[2:5]))
        coeff0 = BigFloat(parts[1]) / parts[2]
        coeff3 = BigFloat(parts[3]) / parts[4]
        value = coeff0 + coeff3 * zeta
        uncertainty = abs(coeff3) * error_zeta + 8eps(BigFloat) * max(one(BigFloat), abs(value))
        Dict(
            "variable" => replace(row[1], r"^\"|\"$" => ""),
            "value" => string(value),
            "uncertainty_estimate" => string(uncertainty),
            "trusted_significant_digits" => 66,
            "precision_bits" => 256,
            "exact_rational_parts" => string.(parts),
            "definition" => "exact rational0 + exact rational3 * Zeta3Finite",
            "error_method" => "propagated independent integral cache error plus BigFloat rounding allowance; not an interval bound",
        )
    end
end
report = Dict(
    "date" => "2026-10-15",
    "julia_version" => string(VERSION),
    "constant_cache" => "numer_out/three_loop_tau_edm/finite_constants.json",
    "zeta3_integrals_repeated_here" => false,
    "complete_four_loop_matching" => false,
    "records" => records,
)

# Exports: computed records

open(joinpath(out, "finite_feedback.toml"), "w") do io

    # Exports: computed records

    TOML.print(io, report; sorted = true)
end
for record in records
    println(record["variable"], " = ", record["value"])
end
