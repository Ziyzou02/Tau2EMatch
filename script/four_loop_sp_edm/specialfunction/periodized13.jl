# Imports and exports are marked at their execution points; no statement is reordered.
# Physical-a endpoint transformations, independent of the earlier sine-a rule.
# Arguments: check|integrate BITS nx nc na a_map B_step B_cutoff
# a_map = sine | korobov2 | korobov3 | de (na ignored for de).

# Imports: packages and calculation modules

include("quadrature.jl")

# Calculation

const PPOUT = joinpath(SFOUT, "endpoint13")

function tanhsinh01(step, cutoff)
    h = parse(FT, step)
    lim = parse(FT, cutoff)
    nodes = FT[]
    weights = FT[]
    for k in 0:10000
        t = h * k
        z = PIVAL * sinh(t)
        z > lim && break
        e = exp(-z)
        p = e / (1 + e)
        w = h*PIVAL*cosh(t)*e / (1 + e)^2
        if k == 0
            push!(nodes, p)
            push!(weights, w)
        else
            0<p<1 - p<1 || error("Rounded endpoint: increase BITS")
            append!(nodes, (p, 1 - p))
            append!(weights, (w, w))
        end
    end
    nodes, weights
end

function transform01(t, kind)
    v = min(t, 1 - t)
    p, j = if kind == "sine"
        sin(PIVAL * v / 2)^2, PIVAL*sin(PIVAL * v / 2)*cos(PIVAL * v / 2)
    elseif kind == "korobov2"
        v^3 * (10 + v * (-15 + 6v)), 30v^2 * (1 - v)^2
    elseif kind == "korobov3"
        v^4 * (35 + v * (-84 + v * (70 - 20v))), 140v^3 * (1 - v)^3
    else
        error("Unknown map")
    end
    t <= one(t) / 2 ? p : 1 - p, j
end

function physical_parts13(v1, v2, a, bn, bw)
    xlo = v1^2 / 4
    c = cos(PIVAL * v2 / 2)
    low = zero(a)
    for j in eachindex(bn)
        low+=bw[j] * (folded13(xlo, c, a, bn[j]) + folded13(xlo, -c, a, bn[j])) / 2
    end
    low-=soft13(a, c) / xlo
    xhi = one(a) / 4 + v1 / (1 - v1)
    cmin = -inv(2sqrt(xhi))
    chi = cmin + (1 - cmin) * v2
    high = sum(bw[j] * folded13(xhi, chi, a, bn[j]) for j in eachindex(bn))
    v1*sin(PIVAL * v2 / 2)^2*low, inv((1 - v1)^2)*(2 / PIVAL)*(1 - cmin)*sqrt(1 - chi^2)*high
end

function pp_record()
    Dict(
        "bits" => BITS,
        "Julia_version" => string(VERSION),
        "dimension" => 4,
        "rigorous_global_error_bound" => false,
        "references" =>
            ["Mori, DOI 10.2977/PRIMS/1145474600", "Borowka et al., arXiv:1811.11720v2, Sec. 2.3"],
    )
end

function pp_save(name, record)
    mkpath(PPOUT)
    path = joinpath(PPOUT, name * ".toml")
    isfile(path) && error("Refusing to overwrite " * path)

    # Exports: computed records

    open(path, "w") do io

        # Exports: computed records

        TOML.print(io, record)
    end
end

function pp_checks()
    nodes, weights = gauss01(32)

    # Calculation

    rows = Any[]
    for kind in ("sine", "korobov2", "korobov3")

        # Calculation

        v = transform01.(nodes, kind)
        p = first.(v)
        w = weights .* last.(v)
        err = maximum(abs(sum(w .* p .^ j) - one(FT) / (j + 1)) for j in 0:5)
        push!(rows, Dict("map" => kind, "polynomial_error" => string(err)))
    end
    bn, bw = tanhsinh01("0.1", "28")
    err = zero(FT)
    for p in (("0.1", "0.3", "0.2"), ("0.7", "0.2", "0.4"), ("0.95", "0.8", "0.9"))
        x, c, v = parse.(FT, p)
        a, j = transform01(v, "sine")
        got = j * sum(physical_parts13(x, c, a, bn, bw))
        expected = point13(x, c, v, bn, bw)
        err = max(err, abs(got - expected) / max(one(FT), abs(expected)))
    end
    rec = pp_record()
    rec["map_checks"] = rows
    rec["original_point_kernel_error"] = string(err)
    rec["all_passed"] =
        all(parse(BigFloat, r["polynomial_error"]) < big"1e-10" for r in rows) && err < FT(1e-9)
    pp_save("periodized_checks_$(BITS)", rec)
    println("CHECKS ", rec["all_passed"], "; kernel ", err)
    rec["all_passed"] || error("Periodized rule audit failed")
end

function pp_integrate(nx, nc, na, kind, step, cutoff)
    xn, xw = gauss01(nx)
    cn, cw = gauss01(nc)
    bn, bw = tanhsinh01(step, cutoff)
    if kind == "de"
        an, aw = tanhsinh01(step, cutoff)
    else
        nodes, weights = gauss01(na)
        pairs = transform01.(nodes, kind)
        an = first.(pairs)
        aw = weights .* last.(pairs)
    end
    low = zero(FT)
    high = zero(FT)
    cl = zero(FT)
    ch = zero(FT)
    peak = zero(FT)
    elapsed = @elapsed for i in 1:nx
        for j in 1:nc, k in eachindex(an)
            l, h = physical_parts13(xn[i], cn[j], an[k], bn, bw)
            w = xw[i]*cw[j]*aw[k]
            dl = w * l - cl
            nl = low + dl
            cl = (nl - low) - dl
            low = nl
            dh = w * h - ch
            nh = high + dh
            ch = (nh - high) - dh
            high = nh
            peak = max(peak, abs(aw[k] * l), abs(aw[k] * h))
        end
        i%max(1, nx÷4) == 0 && (println(kind, " ", i, "/", nx, " ", low + high); flush(stdout))
    end
    result = pp_record()
    merge!(
        result,
        Dict(
            "estimate" => string(low + high),
            "low_radial_piece" => string(low),
            "high_radial_piece" => string(high),
            "nx" => nx,
            "nc" => nc,
            "na" => na,
            "a_map" => kind,
            "B_step" => step,
            "B_cutoff" => cutoff,
            "B_nodes" => length(bn),
            "a_nodes" => length(an),
            "elapsed_seconds" => elapsed,
            "maximum_weighted_piece" => string(peak),
            "all_nodes_weights_at_working_precision" => true,
            "purpose" =>
                BITS == 53 ? "Float64 transformed convergence experiment" :
                "Arbitrary-precision transformed integral",
        ),
    )
    name = replace("periodized_$(BITS)_$(nx)_$(nc)_$(na)_$(kind)_$(step)_$(cutoff)", "." => "p")
    pp_save(name, result)
    println("RESULT ", kind, " ", low + high, " low=", low, " high=", high, " seconds=", elapsed)
end

if ARGS[1] == "check"
    pp_checks()
elseif ARGS[1] == "integrate"
    pp_integrate(parse.(Int, ARGS[3:5])..., ARGS[6:8]...)
elseif ARGS[1] != "library"
    error("Unknown mode")
end
