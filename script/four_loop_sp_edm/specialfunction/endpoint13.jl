# Imports and exports are marked at their execution points; no statement is reordered.
# Endpoint quadrature experiments for the retained, source-averaged I13.
# No historical run, kernel, subtraction prescription or accepted result is changed.
# Usage: endpoint13.jl check|scan|integrate BITS [n_x n_c n_a scheme step cutoff]
# scheme=de uses Takahasi--Mori tanh-sinh on B in (0,1).
# scheme=panel uses a composite Gauss rule at geometric endpoint panels.

# Imports: packages and calculation modules

include("quadrature.jl")

# Calculation

const EPOUT = joinpath(SFOUT, "endpoint13")

function de01(step, cutoff)
    h = parse(FT, step)
    lim = parse(FT, cutoff)
    ns = FT[]
    ws = FT[]
    for j in 0:10000
        t = h * j
        z = PIVAL * sinh(t)
        z > lim && break
        e = exp(-z)
        b = e / (1 + e)
        weight = h*PIVAL*cosh(t)*e / (1 + e)^2
        if j == 0
            push!(ns, b)
            push!(ws, weight)
        else
            b > 0 && 1 - b < 1 || error("Endpoint rounded to 0/1; increase arithmetic precision")
            push!(ns, b)
            push!(ws, weight)
            push!(ns, 1 - b)
            push!(ws, weight)
        end
    end
    p = sortperm(ns)
    ns[p], ws[p]
end

function panel01(order, levels)
    gs, gw = gauss01(order)
    edges = sort(
        unique(
            vcat(
                zero(FT),
                [FT(2)^(-j) for j in 1:levels],
                [1 - FT(2)^(-j) for j in 1:levels],
                one(FT),
            ),
        ),
    )
    ns = FT[]
    ws = FT[]
    for j in 1:(length(edges)-1)
        lo = edges[j]
        span = edges[j+1] - lo
        append!(ns, lo .+ span .* gs)
        append!(ws, span .* gw)
    end
    ns, ws
end

# Low and high radial contributions kept together in the final sum.
# Their diagnostics must not be interpreted as independent physical observables.
function parts13(v1, v2, v3, bn, bw)
    a = (1 - cos(PIVAL * v3)) / 2
    ajac = PIVAL * sin(PIVAL * v3) / 2
    xlo = v1 * v1 / 4
    c = cos(PIVAL * v2 / 2)
    low = zero(a)
    for j in eachindex(bn)
        low+=bw[j] * (folded13(xlo, c, a, bn[j]) + folded13(xlo, -c, a, bn[j])) / 2
    end
    low-=soft13(a, c) / xlo
    xhi = one(a) / 4 + v1 / (1 - v1)
    cmin = -inv(2sqrt(xhi))
    chi = cmin + (1 - cmin) * v2
    high = zero(a)
    for j in eachindex(bn)
        high+=bw[j] * folded13(xhi, chi, a, bn[j])
    end
    ajac*v1*sin(PIVAL * v2 / 2)^2*low,
    ajac*inv((1 - v1)^2)*(2 / PIVAL)*(1 - cmin)*sqrt(1 - chi * chi)*high
end

function endpoint_record()
    Dict(
        "bits" => BITS,
        "Julia_version" => string(VERSION),
        "dimension" => 4,
        "rigorous_global_error_bound" => false,
        "reference" => "Takahasi--Mori double-exponential quadrature; Mori, DOI 10.2977/PRIMS/1145474600",
    )
end

function save_record(name, result)
    mkpath(EPOUT)
    path = joinpath(EPOUT, name * ".toml")
    isfile(path) && error("Refusing to overwrite an existing experiment: " * path)

    # Exports: computed records

    open(path, "w") do io

        # Exports: computed records

        TOML.print(io, result)
    end
end

function checks()
    bn, bw = de01("0.125", BITS == 53 ? "28" : "100")

    # Calculation

    polynomial = maximum(abs(sum(bw .* bn .^ j) - one(FT) / (j + 1)) for j in 0:8)
    logarithm = abs(sum(bw .* log.(bn)) + 1)
    pn, pw = panel01(12, 8)
    panelerr = maximum(abs(sum(pw .* pn .^ j) - one(FT) / (j + 1)) for j in 0:8)
    gn, gw = gauss01(32)
    spliterr = maximum(
        abs(
            sum(parts13(FT(p[1]), FT(p[2]), FT(p[3]), gn, gw)) -
            point13(FT(p[1]), FT(p[2]), FT(p[3]), gn, gw),
        ) for p in ((0.1, 0.3, 0.2), (0.7, 0.2, 0.4), (0.95, 0.8, 0.9))
    )
    result = endpoint_record()
    merge!(
        result,
        Dict(
            "polynomial_error" => string(polynomial),
            "log_endpoint_error" => string(logarithm),
            "panel_polynomial_error" => string(panelerr),
            "split_kernel_error" => string(spliterr),
            "all_passed" =>
                polynomial < FT(1e-8) &&
                logarithm < FT(1e-7) &&
                panelerr < FT(1e-10) &&
                spliterr < FT(1e-9),
        ),
    )
    save_record("checks_$(BITS)", result)
    println(result)
    result["all_passed"] || error("Endpoint rule check failed")
end

function scan()
    rows = Any[]
    # Include the large-x / small-a corners absent from generic kernel tests.
    for point in (
        ("0.1", "0.3", "0.2"),
        ("10", "-0.1", "0.001"),
        ("1000", "0.3", "0.0001"),
        ("1000", "0.3", "0.9999"),
    )
        x, c, a = parse.(FT, point)
        for (scheme, step, cutoff) in
            (("de", "0.2", "24"), ("de", "0.1", "24"), ("de", "0.05", "28"), ("panel", "16", "12"))
            bn, bw =
                scheme == "de" ? de01(step, cutoff) : panel01(parse(Int, step), parse(Int, cutoff))
            value = sum(bw[j] * folded13(x, c, a, bn[j]) for j in eachindex(bn))
            push!(
                rows,
                Dict(
                    "point" => collect(point),
                    "scheme" => scheme,
                    "step" => step,
                    "cutoff" => cutoff,
                    "B_nodes" => length(bn),
                    "value" => string(value),
                ),
            )
        end
    end
    result = endpoint_record()
    result["rows"] = rows
    save_record("scan_$(BITS)", result)
    for r in rows
        println(r)
    end
end

function integrate_endpoint(nx, nc, na, scheme, step, cutoff)
    bn, bw = scheme == "de" ? de01(step, cutoff) : panel01(parse(Int, step), parse(Int, cutoff))
    xn, xw = gauss01(nx)
    cn, cw = gauss01(nc)
    an, aw = gauss01(na)
    low = zero(FT)
    high = zero(FT)
    clow = zero(FT)
    chigh = zero(FT)
    peak = zero(FT)
    elapsed = @elapsed for i in 1:nx
        for j in 1:nc, k in 1:na
            l, h = parts13(xn[i], cn[j], an[k], bn, bw)
            weight = xw[i]*cw[j]*aw[k]
            peak = max(peak, abs(l), abs(h))
            dl = weight * l - clow
            nl = low + dl
            clow = (nl - low) - dl
            low = nl
            dh = weight * h - chigh
            nh = high + dh
            chigh = (nh - high) - dh
            high = nh
        end
        if i%max(1, nx÷4) == 0
            println("x slice ", i, "/", nx, " accumulated ", low + high)
            flush(stdout)
        end
    end
    result = endpoint_record()
    merge!(
        result,
        Dict(
            "estimate" => string(low + high),
            "low_radial_piece" => string(low),
            "high_radial_piece" => string(high),
            "nx" => nx,
            "nc" => nc,
            "na" => na,
            "scheme" => scheme,
            "step" => step,
            "cutoff" => cutoff,
            "B_nodes" => length(bn),
            "elapsed_seconds" => elapsed,
            "maximum_absolute_piece" => string(peak),
            "all_nodes_weights_at_working_precision" => true,
            "purpose" =>
                BITS == 53 ? "Float64 endpoint convergence experiment" :
                "Arbitrary-precision endpoint experiment",
        ),
    )
    key = replace("$(scheme)_$(BITS)_$(nx)_$(nc)_$(na)_$(step)_$(cutoff)", "." => "p")
    save_record(key, result)
    println("RESULT ", result["estimate"], " low=", low, " high=", high, " seconds=", elapsed)
end

mode = isempty(ARGS) ? "check" : ARGS[1]
if mode == "check"
    checks()
elseif mode == "scan"
    scan()
elseif mode == "integrate"
    integrate_endpoint(parse.(Int, ARGS[3:5])..., ARGS[6:8]...)
else
    error("Unknown endpoint experiment mode")
end
