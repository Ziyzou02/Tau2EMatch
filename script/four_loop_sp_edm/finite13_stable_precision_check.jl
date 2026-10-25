# Stable native-I13 point, peak and mapped-representation checks.
# Usage: finite13_stable_precision_check.jl [precision|peak|mapped|all]
# Former entry names remain small wrappers. All result filenames are retained.
include(joinpath(@__DIR__, "finite13_stable.jl"))

# Calculation

function exactpoint13(v; nb = 16)
    bn, bw = gauss01(nb)
    f1, f2, f3, f4 = v
    a = BigFloat((1 - cos(pi * f3)) / 2)
    aj = BigFloat(pi * sin(pi * f3) / 2)
    u = BigFloat(f4 / 2)
    xl = BigFloat(f1 * f1 / 4)
    cl = BigFloat(cos(pi * f2 / 2))
    jl = BigFloat(f1 / 2)
    ml = BigFloat(2sin(pi * f2 / 2)^2)
    xh = BigFloat(1 / 4 + f1 / (1 - f1))
    jh = BigFloat(1 / (1 - f1)^2)
    cmin = -1 / (2sqrt(xh))
    ch = cmin + (1 - cmin) * BigFloat(f2)
    mh = (2 / BigFloat(pi))*(1 - cmin)*sqrt(1 - ch * ch)
    lo = BigFloat(0)
    hi = BigFloat(0)
    for j in eachindex(bn)
        B = BigFloat(bn[j])
        weight = BigFloat(bw[j])
        lo+=weight * (folded13(xl, cl, a, B, u) + folded13(xl, -cl, a, B, u)) / 2
        hi+=weight * folded13(xh, ch, a, B, u)
    end
    lo-=soft_radius13(a, cl, u) / xl
    return aj * (jl*ml*lo + jh*mh*hi)
end
function findpeak13(output = "peak_precision_audit.toml")
    n = 8192
    reps = 8
    rng = MersenneTwister(2026101413)
    shifts = rand(rng, reps, 4)
    bn, bw = gauss01(16)
    bases = (2, 3, 5, 7)
    peaks = zeros(reps)
    points = zeros(reps, 4)
    for i in 1:n
        h = ntuple(j->radical_inverse(i, bases[j]), 4)
        for rep in 1:reps
            v = ntuple(j->unitshift(h[j], shifts[rep, j]), 4)
            f = integrand13(v...; bnodes = bn, bweights = bw)
            if abs(f) > peaks[rep]
                peaks[rep] = abs(f)
                points[rep, :].=v
            end
        end
    end
    results = []
    for rep in 1:reps
        v = Tuple(points[rep, :])
        f = integrand13(v...; bnodes = bn, bweights = bw)
        bf = exactpoint13(v)
        push!(
            results,
            Dict(
                "replica" => rep,
                "point" => collect(v),
                "Float64" => f,
                "160bit" => Float64(bf),
                "difference" => Float64(bf - f),
            ),
        )
        println("rep=$rep point=$v double=$f precise=$bf")
    end

    # Exports: computed records

    open(joinpath(OUT13, output), "w") do io

        # Exports: computed records

        TOML.print(io, Dict("points" => results))
    end
    return results
end

function precision13()
    peak_path = joinpath(OUT13, "peak_precision_audit.toml")
    isfile(peak_path) || findpeak13()
    records = TOML.parsefile(joinpath(OUT13, "peak_precision_audit.toml"))["points"]
    results = []
    for record in records

        # Calculation

        v = Tuple(record["point"])
        f = integrand13(v...; bnodes = gauss01(16)[1], bweights = gauss01(16)[2])
        bf = exactpoint13(v)
        push!(
            results,
            Dict(
                "point" => collect(v),
                "Float64" => f,
                "160bit" => Float64(bf),
                "absolute_residual" => Float64(abs(f - bf)),
            ),
        )
        println("stable=$f precise=$bf residual=$(f - bf)")
    end
    res = maximum(r["absolute_residual"] for r in results)

    # Exports: computed records

    open(joinpath(OUT13, "stable_precision_audit.toml"), "w") do io

        # Exports: computed records

        TOML.print(
            io,
            Dict("points" => results, "maximum_absolute_residual" => res, "AllPassed" => res < 1e-7),
        )
    end

    res < 1e-7 || error("Stable I13 arithmetic check failed")
end

function mapped_checks13()
    records = []
    for (a0, B0, x0, c0, u0) in (
        (0.37, 0.21, 1.9, 0.33, 0.17),
        (0.999999999, 0.81, 0.72, -0.22, 0.13),
        (0.71, 0.32, 41.0, 0.85, 0.41),
    )
        a = BigFloat(a0)
        B = BigFloat(B0)
        x = BigFloat(x0)
        c = BigFloat(c0)
        u = BigFloat(u0)
        z = sqrt(x) * c
        w = 1+x+2z
        b = a * B
        bb = (1 - a) * B
        aa = a + bb
        q1 = a * (1 - a)+2b*(1 - a)*z+b*(1 - b)*x
        q2 = a * (1 - a)+2a*bb*z+bb*(1 - bb)*x
        old1 = a * tau_kernel13(a, b, x, z, u)
        old2 = (1 - a) * tau_kernel13(aa, bb, w, -1 - z, u)
        new1 = mapped_tau_value13(1, a, B, x, z, q1, u)
        new2 = mapped_tau_value13(2, a, B, w, -1 - z, q2, u)
        g1 = polynomials13(a, b, BigFloat(1), x, z)
        m1 = mapped_values13(1, a, B, BigFloat(1), x, z)
        g2 = polynomials13(aa, bb, BigFloat(1), w, -1 - z)
        m2 = mapped_values13(2, a, B, BigFloat(1), w, -1 - z)
        oldh = soft_polynomials13(a, c)
        newh = soft_reflected_polynomials13(1 - a, c)
        row = Dict(
            "point" => [a0, B0, x0, c0, u0],
            "first_residual" => Float64(new1 - old1),
            "second_residual" => Float64(new2 - old2),
            "polynomial1_residual" => Float64(maximum(abs.(collect(m1) .- collect(g1)))),
            "polynomial2_residual" => Float64(maximum(abs.(collect(m2) .- collect(g2)))),
            "soft_reflection_residual" => Float64(maximum(abs.(collect(oldh) .- collect(newh)))),
        )
        push!(records, row)
        println(row)
    end

    # Exports: computed records

    open(joinpath(OUT13, "mapped_value_checks.toml"), "w") do io

        # Exports: computed records

        TOML.print(io, Dict("records" => records))
    end

end

function main_stable_checks(args = ARGS)
    mode = isempty(args) ? "precision" : args[1]
    mode in ("precision", "peak", "mapped", "all") ||
        error("Expected precision, peak, mapped or all")
    if mode in ("peak", "all")
        records = findpeak13("stable_peak_precision_audit.toml")
        open(joinpath(OUT13, "peak_precision_audit.toml"), "w") do io
            TOML.print(io, Dict("points" => records))
        end
    end
    mode in ("precision", "all") && precision13()
    mode in ("mapped", "all") && mapped_checks13()
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_stable_checks()
