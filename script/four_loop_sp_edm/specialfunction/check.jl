# Imports and exports are marked at their execution points; no statement is reordered.
# Independent comparisons to retained pre-reduction parameter kernels.

# Imports: packages and calculation modules

include("quadrature.jl")
module Previous
include(joinpath(@__DIR__, "..", "finite13_stable.jl"))
end
setprecision(BigFloat, BITS)

# Calculation

function source_integral(f, h)
    value = zero(FT)
    for j in 0:10000
        t = h * j
        e = exp(-PIVAL * sinh(t))
        u = e / (1 + e)
        weight = PIVAL*cosh(t)*e / (1 + e)^2
        value+=(j == 0 ? one(FT) / 2 : one(FT))*weight*f(u)
        PIVAL * sinh(t) > (BITS * log(FT(2)) + 48) && break
    end
    2h * value
end
rows = Any[]
for qs in ("0.001", "0.1", "0.249", "0.25", "0.251", "0.333", "1", "10", "1000")
    q = parse(FT, qs)
    h = one(FT) / 40
    expected = collect(moments3(q))
    direct = [source_integral(u->Previous.radial13(u * (1 - u) / q)[j] / q^(j - 1), h) for j in 1:3]
    # first moment carries no Q power; tuple positions 2/3 carry Q^-1/Q^-2.
    direct = [source_integral(u->Previous.radial13(u * (1 - u) / q)[j] / q^(j - 1), h) for j in 1:3]
    err = maximum(abs.(expected .- direct) ./ max.(one(FT), abs.(expected)))
    push!(rows, Dict("kind" => "source_radial_moments", "Q" => qs, "scaled_error" => string(err)))
end
for vals in
    (("0.4", "0.3", "0.2", "0.25"), ("0.7", "-0.2", "0.4", "0.3"), ("0.8", "0.001", "0.2", "0.6"))
    r, c, a, z = parse.(FT, vals)
    direct = source_integral(u->Previous.kernel22(r, c, a, z, u), one(FT) / 40)
    got = kernel22(r, c, a, z)
    push!(
        rows,
        Dict(
            "kind" => "full_22_kernel",
            "point" => collect(vals),
            "scaled_error" => string(abs(got - direct) / max(one(FT), abs(got))),
        ),
    )
end
for vals in
    (("0.1", "0.3", "0.2", "0.4"), ("0.7", "-0.2", "0.4", "0.3"), ("10", "0.2", "0.6", "0.5"))
    x, c, a, b = parse.(FT, vals)
    direct = source_integral(u->Previous.folded13(x, c, a, b, u), one(FT) / 40)
    got = folded13(x, c, a, b)
    push!(
        rows,
        Dict(
            "kind" => "folded_13_kernel",
            "point" => collect(vals),
            "scaled_error" => string(abs(got - direct) / max(one(FT), abs(got))),
        ),
    )
end
for qs in ("0.1", "0.249", "0.25", "0.251", "1", "10")
    q = parse(FT, qs)
    d = q * parse(FT, "1e-12")
    got = dividedS(q + d, q)
    direct = (masterjet(q)[1] - masterjet(q + d)[1]) / d
    push!(
        rows,
        Dict(
            "kind" => "divided_difference",
            "Q" => qs,
            "scaled_error" => string(abs(got - direct) / max(one(FT), abs(got))),
        ),
    )
end
for vals in (("0.3", "0.2"), ("0.49", "0.7"))
    a, c = parse.(FT, vals)
    got = soft13(a, c)
    direct = source_integral(u->Previous.soft_radius13(a, c, u), one(FT) / 40)
    push!(
        rows,
        Dict(
            "kind" => "soft_subtraction_average",
            "scaled_error" => string(abs(got - direct) / max(one(FT), abs(got))),
        ),
    )
end
passed = all(parse(BigFloat, r["scaled_error"]) < big"1e-20" for r in rows)
record = Dict(
    "all_passed" => passed,
    "bits" => BITS,
    "Julia_version" => string(VERSION),
    "checks" => rows,
)

# Exports: computed records

open(joinpath(SFOUT, "kernel_checks_$(BITS).toml"), "w") do io

    # Exports: computed records

    TOML.print(io, record)
end
for r in rows
    println(r)
end
passed || error("A reduced-kernel comparison failed")
