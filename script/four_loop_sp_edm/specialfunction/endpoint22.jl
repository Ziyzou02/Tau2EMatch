# Imports: retained analytic master functions and standard-library record writers.
# Usage: endpoint22.jl integrate BITS nr nc na nb r_map c_map a_map b_map
include("quadrature.jl")

const OUT22_ENDPOINT = joinpath(SFOUT, "endpoint22")

# Calculation: endpoint maps return both distances to avoid subtracting from one.
function endpoint_map22(t, kind)
    kind == "linear" && return t, 1 - t, one(t)
    v = min(t, 1 - t)
    p, jac = if kind == "sine"
        sin(PIVAL * v / 2)^2, PIVAL * sin(PIVAL * v / 2) * cos(PIVAL * v / 2)
    elseif kind == "korobov2"
        v^3 * (10 + v * (-15 + 6v)), 30v^2 * (1 - v)^2
    elseif kind == "korobov3"
        v^4 * (35 + v * (-84 + v * (70 - 20v))), 140v^3 * (1 - v)^3
    else
        error("Unknown endpoint map: $kind")
    end
    t <= one(t) / 2 ? (p, 1 - p, jac) : (1 - p, p, jac)
end

function endpoint_rule22(n, kind)
    nodes, weights = gauss01(n)
    [let (x, xm, jac) = endpoint_map22(nodes[i], kind)
        (x, xm, weights[i] * jac)
    end for i in eachindex(nodes)]
end

# The exact factor 3*r^3 from the measure is absorbed into the rational
# coefficients. h and H are positive sums even at the coupled soft corner.
function geometry22(r, rm, t)
    theta = PIVAL * t / 2
    c, s2 = cos(theta), sin(theta)^2
    r2, r4 = r^2, r^4
    function branch(sign)
        cc = sign * c
        h = rm^2 + 4r * (sign == 1 ? cos(theta / 2)^2 : sin(theta / 2)^2)
        p = s2 * (cc * (1 + r4) + 4r * (1 + r2))
        a1 = cc * (cc^2 - 4) * (1 + r4) - r * (1 + 8cc^2) * (1 + r2) - 4cc * r2 * (2 + cc^2)
        a2 = 3 + 4r2 + 3r4 + (7cc + 2cc^3) * r * (1 + r2) + 8cc^2 * r2
        (h, p, a1, a2)
    end
    (r, r2, s2, branch(1), branch(-1))
end

@inline function branch22(g, branch, a, am, z, w, h0)
    r, r2 = g[1], g[2]
    h, p, a1, a2 = branch
    hh = w * (a + r2 * z) + a * z * h
    q, q0 = hh / h, h0 / h
    ss, weighted = raverages(q)
    first = (p * weighted + a1 * (1 - 4a * z) * ss) / (3h^3)
    second = 2r * a2 * (2a - 1) * (2z - 1) * a * z * dividedS(q, q0) / (3h^4)
    first + second
end

function paired22(g, a, am, b, bm)
    z, w = am * b, am * bm
    h0 = a * am + g[2] * z * (a + w)
    g[3] * am * (branch22(g, g[4], a, am, z, w, h0) + branch22(g, g[5], a, am, z, w, h0))
end

function integrate_endpoint22(orders, maps)
    rules = [endpoint_rule22(orders[i], maps[i]) for i in 1:4]
    totals, absolute, peaks, corner = [zeros(FT, orders[1]) for _ in 1:4]
    Threads.@threads for i in eachindex(rules[1])
        r, rm, wr = rules[1][i]
        acc, correction, ab, peak, co = ntuple(_ -> zero(FT), 5)
        for (t, tm, wc) in rules[2]
            g = geometry22(r, rm, t)
            for (a, am, wa) in rules[3], (b, bm, wb) in rules[4]
                f = paired22(g, a, am, b, bm)
                value = wc * wa * wb * f
                yy = value - correction
                next = acc + yy
                correction = (next - acc) - yy
                acc = next
                ab += abs(value)
                peak = max(peak, abs(f))
                r > FT(9) / 10 && t < one(FT) / 10 && (co += value)
            end
        end
        totals[i], absolute[i], peaks[i], corner[i] = wr * acc, wr * ab, peak, wr * co
    end
    Dict(
        "estimate" => string(sum(totals)),
        "absolute_integral_estimate" => string(sum(absolute)),
        "maximum_absolute_paired_kernel" => string(maximum(peaks)),
        "r_above_0p9_theta_coordinate_below_0p1" => string(sum(corner)),
        "orders" => collect(orders), "maps" => collect(maps),
        "evaluations" => prod(orders),
    )
end

function record_endpoint22(result)
    result["bits"] = BITS
    result["Julia_version"] = string(VERSION)
    result["threads"] = Threads.nthreads()
    result["domain"] = "r in (0,1), theta in (0,pi/2), a in (0,1), z=(1-a)*b with b in (0,1); c=+/-cos(theta) paired"
    result["measure"] = "3*r^3*sin(theta)^2*(1-a), with 3*r^3 absorbed algebraically into coefficients; all four map Jacobians included"
    result["historical_results_overwritten"] = false
    result["error_meaning"] = "Fixed quadrature rule only; convergence and independent checks are required before assigning uncertainty"
    result
end

# Exports: original result names for one rule or a configured batch.
function write_endpoint22(orders, maps; config_path = nothing)
    elapsed = @elapsed result = integrate_endpoint22(orders, maps)
    record_endpoint22(result)
    result["elapsed_seconds"] = elapsed
    if config_path !== nothing
        result["config_file"] = replace(relpath(config_path, SFROOT), "\\" => "/")
    end
    mkpath(OUT22_ENDPOINT)
    name = "gauss_$(BITS)_$(join(orders, '_'))_$(join(maps, '_')).toml"
    open(joinpath(OUT22_ENDPOINT, name), "w") do io
        TOML.print(io, result; sorted = true)
    end
    println(name, ": ", result["estimate"], " seconds=", elapsed)
    flush(stdout)
end

function main_endpoint22_batch(config_name)
    config_path = normpath(joinpath(@__DIR__, config_name))
    config = TOML.parsefile(config_path)
    for job in config["jobs"]
        write_endpoint22(Tuple(job["orders"]), Tuple(job["maps"]); config_path)
    end
end

function main_endpoint22(args = ARGS)
    isempty(args) && error("Usage: endpoint22.jl integrate BITS nr nc na nb r_map c_map a_map b_map; or batch BITS config.toml")
    if args[1] in ("batch", "refine")
        length(args) == 3 || error("Usage: endpoint22.jl batch BITS config.toml")
        return main_endpoint22_batch(args[3])
    end
    args[1] == "integrate" || error("Expected integrate or batch")
    length(args) == 10 || error("Expected BITS, four orders and four maps")
    write_endpoint22(Tuple(parse.(Int, args[3:6])), Tuple(args[7:10]))
end
abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_endpoint22()
