# Imports and exports are marked at their execution points; no statement is reordered.
# Native D4 finite 1+3 parameter integral from current exact-D scalarcache.
# The full matched result additionally requires the audited D-dimensional conversion.

# Imports: packages and calculation modules

using Random, TOML
setprecision(BigFloat, 160)

# Calculation

const ROOT13 = normpath(joinpath(@__DIR__, "..", ".."))
const OUT13 = joinpath(ROOT13, "numer_out", "four_loop_sp_edm", "finite13")

# Imports: packages and calculation modules

include(joinpath(OUT13, "kernel.jl"))
include(joinpath(OUT13, "soft_kernel.jl"))
include(joinpath(OUT13, "low_first_kernel.jl"))
include(joinpath(OUT13, "low_second_kernel.jl"))
include(joinpath(OUT13, "low_first_reflected_kernel.jl"))
include(joinpath(OUT13, "low_second_reflected_kernel.jl"))
include(joinpath(OUT13, "soft_reflected_kernel.jl"))
include(joinpath(OUT13, "mapped_first_kernel.jl"))
include(joinpath(OUT13, "mapped_second_kernel.jl"))
include(joinpath(OUT13, "mapped_first_reflected_kernel.jl"))
include(joinpath(OUT13, "mapped_second_reflected_kernel.jl"))
include(joinpath(@__DIR__, "finite22.jl"))

@inline function li2unit13(x)
    x == 0 && return 0.0
    x == 1 && return oftype(x, pi)^2 / 6
    if x > 0.5
        return oftype(x, pi)^2 / 6 - log(x) * log1p(-x) - li2unit13(1 - x)
    end
    term = x
    ans = x
    for j in 2:400
        term*=x
        delta = term / (j * j)
        ans+=delta
        abs(delta) < eps(typeof(x)) * max(abs(ans), oftype(x, 1e-300)) && break
    end
    return ans
end
@inline function Im_series13(m, d)
    value = one(d) / (m - 1)^2
    coefficient = one(d) / (m * (m - 1))
    power = d
    for j in 1:100
        delta = coefficient * power
        value+=delta
        abs(delta) < eps(typeof(d)) * max(abs(value), oftype(d, 1e-300)) && break
        coefficient*=j
        coefficient/=m + j
        power*=-d
    end
    return value
end
@inline function radial13(k)
    k = max(k, 1e-300)
    j =
        k < 0.5 ? log(k) * log1p(-k) + li2unit13(k) :
        k <= 1 ? oftype(k, pi)^2 / 6 - li2unit13(1 - k) :
        oftype(k, pi)^2 / 6+li2unit13(1 - 1 / k)+log(k)^2 / 2
    d = k - 1
    if abs(d) < 1 / 8
        q = Im_series13(2, d)
        r = Im_series13(3, d)
    else
        q = k * log(k) / d
        r = k * (1 - k + k * log(k)) / (2d * d)
    end
    return j - q - r, r, q - r
end
@inline function tau_kernel13(a, b, y, zeta, u)
    if y > 1
        xi = 1 / y
        zi = zeta / y
        wi = 1+xi+2zi
        qi = a*(1 - a)*xi+b * (1 - b)+2b*(1 - a)*zi
        jm, j0, j1 = radial13(u*(1 - u)*xi / qi)
        g7, g8, g9 = polynomials13(a, b, xi, one(xi), zi)
        return (1 - a)*b*(g7 * jm+g8 * j0 / qi+g9 * j1 / (qi * qi)) / (12y * wi^4)
    end
    w = 1+y+2zeta
    q = a * (1 - a)+b*(1 - b)*y+2b*(1 - a)*zeta
    q = max(q, 1e-300)
    jm, j0, j1 = radial13(u * (1 - u) / q)
    g7, g8, g9 = polynomials13(a, b, 1.0, y, zeta)
    return (1 - a)*b*(g7 * jm+g8 * j0 / q+g9 * j1 / (q * q)) / (12*y^4*w^4)
end
@inline function radial4_13(k)
    jm, i3, j1 = radial13(k)
    i2 = i3 + j1
    base = jm+i2+i3
    d = k - 1
    i4 =
        abs(d) < 1 / 8 ? Im_series13(4, d) :
        k * (0.5 - 2k + 1.5k * k - k*k*log(k)) / (3 * (1 - k)^3)
    return base - i2 - i3 - i4, i4, i3 - i4, i2 - 2i3 + i4
end
@inline function soft_radius13(a, c, u)
    q = a * (1 - a)
    j0, j1, j2, j3 = radial4_13(u * (1 - u) / q)
    h0, h1, h2, h3 = a < 1 / 2 ? soft_polynomials13(a, c) : soft_reflected_polynomials13(1 - a, c)
    return h0 * j0+h1 * j1 / q+h2 * j2 / (q * q)+h3 * j3 / (q*q*q)
end
@inline function mapped_values13(which, a, B, x, y, zeta)
    if which == 1
        return a < 1 / 2 ? mapped_first_polynomials13(a, B, x, y, zeta) :
               mapped_first_reflected_polynomials13(1 - a, B, x, y, zeta)
    end
    return a < 1 / 2 ? mapped_second_polynomials13(a, B, x, y, zeta) :
           mapped_second_reflected_polynomials13(1 - a, B, x, y, zeta)
end
@inline function mapped_tau_value13(which, a, B, y, zeta, q, u)
    jm, j0, j1 = radial13(u * (1 - u) / q)
    pref = which == 1 ? a*a*(1 - a)*B : (1 - a)^3*B*(1 - B)
    if y > 1
        xi = 1 / y
        zi = zeta / y
        wi = 1+xi+2zi
        qi = q / y
        g7, g8, g9 = mapped_values13(which, a, B, xi, one(xi), zi)
        return pref * (g7 * jm+g8 * j0 / qi+g9 * j1 / (qi * qi)) / (12y * wi^4)
    end
    g7, g8, g9 = mapped_values13(which, a, B, one(y), y, zeta)
    w = 1+y+2zeta
    return pref * (g7 * jm+g8 * j0 / q+g9 * j1 / (q * q)) / (12y^4 * w^4)
end
@inline function folded13(x, c, a, B, u)
    eta = sqrt(x)
    zeta = eta * c
    w = 1+x+2zeta
    b = a * B
    b2 = (1 - a) * B
    a2 = a + b2
    if x < 1 / 4
        q1 = a * (1 - a)+2b*(1 - a)*zeta+b*(1 - b)*x
        q2 = a * (1 - a)+2a*b2*zeta+b2*(1 - b2)*x
        j11, j12, j13 = radial13(u * (1 - u) / q1)
        j21, j22, j23 = radial13(u * (1 - u) / q2)
        h11, h12, h13 =
            a < 1 / 2 ? low_first_polynomials13(a, B, c, eta) :
            low_first_reflected_polynomials13(1 - a, B, c, eta)
        h21, h22, h23 =
            a < 1 / 2 ? low_second_polynomials13(a, B, c, eta) :
            low_second_reflected_polynomials13(1 - a, B, c, eta)
        first = a*a*(1 - a)*B*(h11 * j11+h12 * j12 / q1+h13 * j13 / (q1 * q1))
        second = (1 - a)^3*B*(1 - B)*(h21 * j21+h22 * j22 / q2+h23 * j23 / (q2 * q2))
        return (first + second) / (12eta^3 * w^4)
    end
    q1 = a * (1 - a)+2b*(1 - a)*zeta+b*(1 - b)*x
    q2 = a * (1 - a)+2a*b2*zeta+b2*(1 - b2)*x
    return x * (
        mapped_tau_value13(1, a, B, x, zeta, q1, u) +
        mapped_tau_value13(2, a, B, w, -1 - zeta, q2, u)
    )
end

# Calculation

function soft_test13()
    ns, ws = gauss01(12)
    report = []
    for x in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
        a = 0.37
        c = 0.42
        u = 0.29
        folded = sum(
            ws[j] * (
                folded13(BigFloat(x), BigFloat(c), BigFloat(a), BigFloat(ns[j]), BigFloat(u)) +
                folded13(BigFloat(x), -BigFloat(c), BigFloat(a), BigFloat(ns[j]), BigFloat(u))
            ) / 2 for j in eachindex(ns)
        )
        s = soft_radius13(BigFloat(a), BigFloat(c), BigFloat(u))
        push!(
            report,
            Dict(
                "x" => x,
                "x_times_folded" => Float64(x * folded),
                "analytic_soft" => Float64(s),
                "relative" => Float64((x * folded - s) / s),
            ),
        )
        println("soft x=$x: xfold=$(x * folded) expected=$s residual=$(x * folded - s)")
    end
    return report
end
const B_NODES13, B_WEIGHTS13 = gauss01(12)
@inline function integrand13(
    v1,
    v2,
    v3,
    v4;
    bnodes = B_NODES13,
    bweights = B_WEIGHTS13,
    map = "sine",
)
    a = (1 - cos(pi * v3)) / 2
    ajac = pi * sin(pi * v3) / 2
    u = v4 / 2
    # Ordinary-soft x<1/4: angular signs paired, exact zero-integral residue subtracted.
    xlo = v1 * v1 / 4
    xjaclo = v1 / 2
    c = cos(pi * v2 / 2)
    thetafaclo = 2sin(pi * v2 / 2)^2
    if xlo < 1e-8
        bx = BigFloat(xlo)
        bc = BigFloat(c)
        ba = BigFloat(a)
        bu = BigFloat(u)
        exactlow = BigFloat(0)
        @inbounds for j in eachindex(bnodes)
            exactlow+=BigFloat(bweights[j]) * (
                folded13(bx, bc, ba, BigFloat(bnodes[j]), bu) +
                folded13(bx, -bc, ba, BigFloat(bnodes[j]), bu)
            ) / 2
        end
        low = Float64(exactlow - soft_radius13(ba, bc, bu) / bx)
    else
        low = 0.0
        @inbounds for j in eachindex(bnodes)
            low+=bweights[j] *
                 (folded13(xlo, c, a, bnodes[j], u) + folded13(xlo, -c, a, bnodes[j], u)) / 2
        end
        low-=soft_radius13(a, c, u) / xlo
    end
    # Remaining folded halfspace Y<=W.
    xhi = 1 / 4 + v1 / (1 - v1)
    xjachi = 1 / (1 - v1)^2
    cmin = -1 / (2sqrt(xhi))
    chi = cmin + (1 - cmin) * v2
    thetafachi = (2 / pi)*(1 - cmin)*sqrt(max(0.0, 1 - chi * chi))
    high = 0.0
    @inbounds for j in eachindex(bnodes)
        high+=bweights[j] * folded13(xhi, chi, a, bnodes[j], u)
    end
    return ajac * (xjaclo*thetafaclo*low + xjachi*thetafachi*high)
end
function gauss13(n, nb)
    nodes, weights = gauss01(n)
    bn, bw = gauss01(nb)
    ans = 0.0
    comp = 0.0
    peak = 0.0
    for i1 in 1:n, i2 in 1:n, i3 in 1:n, i4 in 1:n
        f = integrand13(nodes[i1], nodes[i2], nodes[i3], nodes[i4]; bnodes = bn, bweights = bw)
        peak = max(peak, abs(f))
        v = f*weights[i1]*weights[i2]*weights[i3]*weights[i4]
        v-=comp
        s = ans + v
        comp = (s - ans) - v
        ans = s
    end
    return Dict(
        "method" => "GaussLegendreFoldedSoftSubtracted",
        "order" => n,
        "tau_split_order" => nb,
        "estimate" => ans,
        "peak" => peak,
        "evaluations" => 3*n^4*nb,
    )
end
function randomized13(n, reps, seed; method = "halton", nb = 12)
    bn, bw = gauss01(nb)
    rng = MersenneTwister(seed)
    shifts = rand(rng, reps, 4)
    totals = zeros(reps)
    comps = zeros(reps)
    peaks = zeros(reps)
    bases = (2, 3, 5, 7)
    for i in 1:n
        h = ntuple(j->radical_inverse(i, bases[j]), 4)
        for rep in 1:reps
            v = ntuple(j->unitshift(h[j], shifts[rep, j]), 4)
            f = integrand13(v...; bnodes = bn, bweights = bw)
            isfinite(f) || error("nonfinite13 at $v")
            peaks[rep] = max(peaks[rep], abs(f))
            delta = f - comps[rep]
            ss = totals[rep] + delta
            comps[rep] = (ss - totals[rep]) - delta
            totals[rep] = ss
        end
    end
    estimates = totals / n
    avg = sum(estimates) / reps
    stderr = sqrt(sum((estimates .- avg) .^ 2) / (reps * (reps - 1)))
    return Dict(
        "method" => "RandomizedHaltonFoldedSoftSubtracted",
        "points_per_replica" => n,
        "replicas" => reps,
        "seed" => seed,
        "tau_split_order" => nb,
        "estimate" => avg,
        "standard_error" => stderr,
        "replica_estimates" => estimates,
        "peaks" => peaks,
    )
end
function main13()
    if !isempty(ARGS) && ARGS[1] == "soft_test"
        report = soft_test13()

        # Exports: computed records

        open(joinpath(OUT13, "stable_soft_limit_test.toml"), "w") do io

            # Exports: computed records

            TOML.print(io, Dict("reports" => report))
        end
        return
    end
    method = length(ARGS) >= 1 ? ARGS[1] : "gauss"
    n = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 12
    nb = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 12
    elapsed =
        @elapsed result=(method == "gauss" ? gauss13(n, nb) : randomized13(n, 8, 2026101413; nb))
    result["elapsed_seconds"] = elapsed
    result["Julia_version"] = string(VERSION)
    result["scope"] = "NativeD4 finiteparameterintegral; fullDmatchingnotyetcertified"

    # Exports: computed records

    open(joinpath(OUT13, "stable_$(method)_$(n)_$(nb).toml"), "w") do io
        TOML.print(io, result)
    end
    println("native13 $method n=$n nb=$nb: $(result["estimate"]), seconds=$elapsed")
end
abspath(PROGRAM_FILE) == (@__FILE__) && main13()
