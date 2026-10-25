# Imports and exports are marked at their execution points; no statement is reordered.
# Finite, parameter-independent cache after the symbolic master evaluation.
# Run with --startup-file=no --project=script/three_loop_tau_edm.
# Neither literature EDM coefficients nor floating-point main integrals enter.

# Imports: packages and calculation modules

using QuadGK

# Calculation

root = dirname(dirname(@__DIR__))
out = joinpath(root, "numer_out", "three_loop_tau_edm")

function json_string(x::AbstractString)
    "\"" *
    replace(x, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "\\r", "\t" => "\\t") *
    "\""
end
function write_json(io, x)
    if x isa AbstractDict
        print(io, "{")
        for (i, (k, v)) in enumerate(sort!(collect(x); by = first))
            i > 1 && print(io, ",")
            print(io, json_string(string(k)), ":")
            write_json(io, v)
        end
        print(io, "}")
    elseif x isa AbstractVector
        print(io, "[")
        for (i, v) in enumerate(x)
            i > 1 && print(io, ",")
            write_json(io, v)
        end
        print(io, "]")
    elseif x isa AbstractString
        print(io, json_string(x))
    elseif x isa Bool
        print(io, x ? "true" : "false")
    elseif x isa Integer
        print(io, x)
    else
        error("Record values must be strings, integers, booleans, arrays or dictionaries.")
    end
end

runs = Dict{String,Any}[]
for bits in (64, 128, 256)
    run = setprecision(BigFloat, bits) do
        # BigFloat literals avoid an accidental Float64 tolerance or prefactor.
        tolerance = BigFloat(2)^(-bits + 24)
        f_unit(x) = iszero(x) ? BigFloat(Inf) : x == 1 ? zero(x) : log(x)^2 / (2 * (1 - x))
        f_halfline(t) = iszero(t) ? zero(t) : t^2 / (2 * expm1(t))
        z1, e1 = quadgk(
            f_unit,
            BigFloat(0),
            BigFloat(1) / 2,
            BigFloat(1);
            rtol = tolerance,
            order = 31,
            maxevals = 10^7,
        )
        z2, e2 = quadgk(
            f_halfline,
            BigFloat(0),
            BigFloat(1),
            BigFloat(10),
            BigFloat(Inf);
            rtol = tolerance,
            order = 31,
            maxevals = 10^7,
        )
        difference = abs(z1 - z2)
        # QuadGK errors are estimators, not interval-certified bounds.
        # Include roundoff allowance and inter-representation disagreement,
        # then discard two decimal digits as a conservative reporting margin.
        uncertainty = max(e1, e2, difference, abs(z1) * BigFloat(2)^(-bits + 4))
        digits = max(0, floor(Int, -log10(uncertainty / abs(z1))) - 2)
        Dict{String,Any}(
            "precision_bits" => bits,
            "relative_tolerance" => string(tolerance),
            "unit_interval_value" => string(z1),
            "unit_interval_error_estimate" => string(e1),
            "halfline_value" => string(z2),
            "halfline_error_estimate" => string(e2),
            "representation_difference" => string(difference),
            "conservative_uncertainty_estimate" => string(uncertainty),
            "trusted_significant_digits" => digits,
            "representation_agreement_passed" =>
                difference <= 8 * (e1 + e2 + abs(z1) * BigFloat(2)^(-bits + 4)),
        )
    end
    push!(runs, run)
    println(
        "bits=",
        bits,
        "; zeta3=",
        run["unit_interval_value"],
        "; trusted digits=",
        run["trusted_significant_digits"],
        "; crosscheck=",
        run["representation_agreement_passed"],
    )
end

precision_checks = Dict{String,Any}[]
setprecision(BigFloat, 320) do
    highest = parse(BigFloat, runs[end]["unit_interval_value"])
    for run in runs[1:(end-1)]
        difference = abs(parse(BigFloat, run["unit_interval_value"]) - highest)
        estimate = parse(BigFloat, run["conservative_uncertainty_estimate"])
        push!(
            precision_checks,
            Dict(
                "precision_bits" => run["precision_bits"],
                "difference_from_256_bit" => string(difference),
                "within_reported_estimate" => difference <= 8 * estimate,
            ),
        )
    end
end

record = Dict{String,Any}(
    "variable" => "Zeta3Finite",
    "exact_expression" => "Zeta[3]",
    "definition_unit_interval" => "(1/2) integral_0^1 log(x)^2/(1-x) dx",
    "definition_halfline" => "(1/2) integral_0^Infinity t^2/(exp(t)-1) dt",
    "convergence" => "At x=0 log(x)^2 is integrable; x=1 integrand vanishes linearly. At t=0 integrand~t/2; at infinity it decays as t^2 exp(-t)/2.",
    "parameter_independence" => "No masses, external momenta, couplings, renormalization scales or regulator parameters occur.",
    "julia_version" => string(VERSION),
    "quadgk_version" => string(Base.pkgversion(QuadGK)),
    "startup_file" => false,
    "algorithm" => "Adaptive Gauss-Kronrod, BigFloat, order=31; intervals [0,1/2,1] and [0,1,10,Infinity].",
    "error_method" => "QuadGK embedded-rule estimates, independent integral representation, 64/128/256-bit precision refinement and two-digit margin; not interval-certified.",
    "runs" => runs,
    "precision_checks" => precision_checks,
    "cache" => Dict(
        "value" => runs[end]["unit_interval_value"],
        "trusted_significant_digits" => runs[end]["trusted_significant_digits"],
        "uncertainty_estimate" => runs[end]["conservative_uncertainty_estimate"],
    ),
)

# Exports: computed records

open(joinpath(out, "finite_constants.json"), "w") do io
    write_json(io, record)
    println(io)
end
if !all(r["representation_agreement_passed"] for r in runs) ||
   !all(r["within_reported_estimate"] for r in precision_checks)
    error("Finite constant integration cross-check failed; inspect finite_constants.json.")
end
