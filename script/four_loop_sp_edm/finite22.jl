# Imports and exports are marked at their execution points; no statement is reordered.
# Finite 2+2 matching constant, after exact symbolic subloop and radial integration.
# Standard libraries only. No historical numerical answer is an input.

# Imports: packages and calculation modules

using Random, TOML

# Calculation

const ROOT22 = normpath(joinpath(@__DIR__, "..", ".."))
const OUT22 = joinpath(ROOT22, "numer_out", "four_loop_sp_edm", "finite22")

# Imports: packages and calculation modules

include(joinpath(OUT22, "kernel.jl"))

# R(a,b)=int_0^infty dv/((1+av)(1+bv)).
@inline function radialR(a, b)
    t = (a - b) / b
    if abs(t) < 1e-5
        return (1 - t / 2 + t * t / 3 - t^3 / 4 + t^4 / 5) / b
    end
    return log(a / b) / (a - b)
end
# Coincident limit of T(a,a,b), including its triple-coincident limit.
@inline function radialTcoincident(a, b)
    t = (a - b) / b
    if abs(t) < 1e-3
        return (1 / 2 - 2t / 3 + 3t * t / 4 - 4t^3 / 5 + 5t^4 / 6 - 6t^5 / 7) / (b * b)
    end
    return (log(a / b) - (a - b) / a) / (a - b)^2
end
# T(a,d,b)=int_0^infty v dv/((1+av)(1+dv)(1+bv)).
@inline function radialT(a, d, b)
    if abs(a - d) < 1e-5 * min(a, d)
        return radialTcoincident((a + d) / 2, b)
    end
    return (radialR(a, b) - radialR(d, b)) / (d - a)
end

@inline function kernel22(r, c, alpha, z, u)
    x = r * r
    az = alpha * z
    h = 1+x+2r * c
    h0 = alpha * (1 - alpha) + x*z*(1 - z)
    hh = h0 + 2r*c*az
    b = h*u*(1 - u)
    cp, cs, ct = coeff22(r, c)
    w1 = 1 - 4az
    w2 = (2alpha - 1) * (2z - 1)
    rr = radialR(hh, b)
    tt = radialT(hh, h0, b)
    return (cp * (1 - 2u * (1 - u)) + cs * w1) * rr + 2ct*w2*az*tt
end

# x=r^2, x in [0,1] after exchange folding; theta in [0,pi/2] with
# both angular signs paired to remove the leading odd single-soft term.
# alpha,z are full triangle coordinates, u in [0,1/2] after its reflection.
@inline function integrand22(v1, v2, v3, v4, v5)
    r = v1
    theta = (pi / 2) * v2
    c = cos(theta)
    alpha = v3
    z = (1 - alpha) * v4
    u = v5 / 2
    val = kernel22(r, c, alpha, z, u) + kernel22(r, -c, alpha, z, u)
    return 3*r^3*sin(theta)^2*(1 - alpha)*val
end

@inline function radical_inverse(n::Int, base::Int)
    a = 0.0
    f = 1.0 / base
    while n > 0
        n, d = divrem(n, base)
        a+=d * f
        f/=base
    end
    return a
end
@inline unitshift(x, s) = max(2.0^-50, min(1 - 2.0^-50, mod(x + s, 1.0)))

# Calculation

function integrate22(n, reps, seed; method = "halton")
    rng = MersenneTwister(seed)
    shifts = rand(rng, reps, 5)
    sums = zeros(reps)
    comps = zeros(reps)
    peaks = zeros(reps)
    bases = (2, 3, 5, 7, 11)
    # A second independently constructed rank-one randomized lattice provides
    # an algorithm cross-check. Every generator component is odd modulo n.
    generators = method == "lattice" ? [rand(rng, 1:(n÷2)) * 2 - 1 for _ in 1:5] : Int[]
    for i in 1:n
        h =
            method == "halton" ? ntuple(j->radical_inverse(i, bases[j]), 5) :
            ntuple(j->mod(i * generators[j], n) / n, 5)
        for rep in 1:reps
            v = ntuple(j->unitshift(h[j], shifts[rep, j]), 5)
            f = integrand22(v...)
            if !isfinite(f)
                error("Nonfinite finite22 integrand at $(v)")
            end
            peaks[rep] = max(peaks[rep], abs(f))
            y = f - comps[rep]
            t = sums[rep] + y
            comps[rep] = (t - sums[rep]) - y
            sums[rep] = t
        end
    end
    means = sums / n
    avg = sum(means) / reps
    stderr = sqrt(sum((means .- avg) .^ 2) / (reps * (reps - 1)))
    return Dict(
        "method" => method,
        "points_per_replica" => n,
        "replicas" => reps,
        "seed" => seed,
        "estimate" => avg,
        "standard_error" => stderr,
        "replica_estimates" => means,
        "maximum_absolute_integrand" => peaks,
        "lattice_generator" => generators,
    )
end

function gauss01(n)
    nodes = zeros(n)
    weights = zeros(n)
    for i in 1:((n+1)÷2)
        z = cos(pi * (i - 0.25) / (n + 0.5))
        dp = 0.0
        for iteration in 1:50
            p0 = 1.0
            p1 = z
            for j in 2:n
                p0, p1 = p1, ((2j - 1)*z*p1 - (j - 1) * p0) / j
            end
            dp = n * (z * p1 - p0) / (z * z - 1)
            zn = z - p1 / dp
            if abs(zn - z) < 4eps(Float64)
                z = zn
                break
            end
            z = zn
        end
        w = 1 / ((1 - z * z)*dp*dp)
        nodes[i] = (1 - z) / 2
        nodes[n+1-i] = (1 + z) / 2
        weights[i] = w
        weights[n+1-i] = w
    end
    return nodes, weights
end
function integrate22gauss(n, map)
    ns, ws = gauss01(n)
    sums = zeros(n)
    peaks = zeros(n)
    # Endpoint maps reduce logarithmic corner singularities. The sine-squared
    # map for both triangle coordinates is independent of the QMC algorithm.
    mapped = map == "sine" ? sin.(pi / 2 .* ns) .^ 2 : ns .^ 2
    jac = map == "sine" ? pi .* sin.(pi / 2 .* ns) .* cos.(pi / 2 .* ns) : 2 .* ns
    Threads.@threads for i in 1:n
        acc = 0.0
        co = 0.0
        pk = 0.0
        for j in 1:n, k in 1:n, l in 1:n, o in 1:n
            f = integrand22(ns[i], ns[j], mapped[k], mapped[l], ns[o]^2)
            value = f*ws[j]*ws[k]*ws[l]*ws[o]*jac[k]*jac[l]*2ns[o]
            pk = max(pk, abs(f))
            yy = value - co
            t = acc + yy
            co = (t - acc) - yy
            acc = t
        end
        sums[i] = acc * ws[i]
        peaks[i] = pk
    end
    return Dict(
        "method" => "gauss",
        "order" => n,
        "endpoint_map" => map,
        "evaluations" => n^5,
        "estimate" => sum(sums),
        "maximum_absolute_integrand" => maximum(peaks),
    )
end

function main22()
    n = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 262144
    reps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 12
    method = length(ARGS) >= 3 ? ARGS[3] : "halton"
    seed = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 2026101401
    elapsed = @elapsed result=(
        method == "gauss" ? integrate22gauss(n, "sine") :
        method == "gauss_square" ? integrate22gauss(n, "square") :
        integrate22(n, reps, seed; method)
    )
    result["elapsed_seconds"] = elapsed
    result["Julia_version"] = string(VERSION)
    result["working_precision"] = "Float64 with compensated accumulation; stable coincident radial limits"
    result["domain"] = "r in (0,1), theta in (0,pi/2), alpha in (0,1), z=(1-alpha)*v4, u=v5/2"
    result["measure"] = "3*r^3*sin(theta)^2*(1-alpha); angular c and -c paired; x reciprocal and u reflection folded"
    result["error_method"] = "Standard error across independently randomized shifts; convergence and independent lattice cross-check required"
    path = joinpath(OUT22, "$(method)_$(n)_$(reps).toml")

    # Exports: computed records

    open(path, "w") do io

        # Exports: computed records

        TOML.print(io, result)
    end
    println(
        "F22 $(method) N=$(n) replicas=$(reps): $(result["estimate"]) +/- $(get(result,"standard_error","refinement required")), seconds=$(elapsed)",
    )
end
abspath(PROGRAM_FILE) == (@__FILE__) && main22()
