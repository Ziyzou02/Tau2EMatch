# Imports and exports are marked at their execution points; no statement is reordered.
# Finite 2+2 matching constant, after exact symbolic subloop and radial integration.
# Standard libraries only. No historical numerical answer is an input.

# Imports: packages and calculation modules

using TOML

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
function integrate22gauss(n)
    ns, ws = gauss01(n)
    sums = zeros(n)
    peaks = zeros(n)
    # Use the sine-squared map for both triangle coordinates.
    mapped = sin.(pi / 2 .* ns) .^ 2
    jac = pi .* sin.(pi / 2 .* ns) .* cos.(pi / 2 .* ns)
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
        "endpoint_map" => "sine",
        "evaluations" => n^5,
        "estimate" => sum(sums),
        "maximum_absolute_integrand" => maximum(peaks),
    )
end

function main22()
    length(ARGS) <= 1 || error("Usage: finite22.jl [order]")
    n = isempty(ARGS) ? 80 : parse(Int, only(ARGS))
    n >= 2 || error("Gauss order must be at least two")
    elapsed = @elapsed result = integrate22gauss(n)
    result["elapsed_seconds"] = elapsed
    result["Julia_version"] = string(VERSION)
    result["working_precision"] = "Float64 with compensated accumulation; stable coincident radial limits"
    result["domain"] = "r in (0,1), theta in (0,pi/2), alpha in (0,1), z=(1-alpha)*v4, u=v5/2"
    result["measure"] = "3*r^3*sin(theta)^2*(1-alpha); angular c and -c paired; x reciprocal and u reflection folded"
    result["error_method"] = "Compare this five-dimensional estimate with the refined I22 endpoint integral."
    path = joinpath(OUT22, "gauss_$(n)_1.toml")
    open(path, "w") do io
        TOML.print(io, result)
    end
    println("F22 Gauss N=$(n): $(result["estimate"]), seconds=$(elapsed)")
end
abspath(PROGRAM_FILE) == (@__FILE__) && main22()
