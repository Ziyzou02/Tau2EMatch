# Imports and exports are marked at their execution points; no statement is reordered.
# Four-dimensional finite integrals after exact source-parameter integration.
# Runs are new records; historical accepted results are never overwritten.

# Imports: packages and calculation modules

using TOML

# Calculation

const SFROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SFOUT = joinpath(SFROOT, "numer_out", "four_loop_sp_edm", "specialfunction")
const BITS = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 192
setprecision(BigFloat, BITS)
const FT = BITS == 53 ? Float64 : BigFloat
const PIVAL = FT(pi)
const CLAUSEN = [
    FT(
        parse(BigFloat, replace(split(s, '\t')[1], "\"" => "")) /
        parse(BigFloat, replace(split(s, '\t')[2], "\"" => "")),
    ) for s in readlines(joinpath(SFOUT, "clausen_coefficients.tsv")) if !isempty(s)
]
const QCOEF = let h = zero(FT), l = log(FT(4)), v = FT[]
    for j in 0:max(80, BITS+16)
        j > 0 && (h+=one(FT) / j)
        push!(v, 4*(-one(FT))^j*(l + h) / (2j + 1))
    end
    v
end
for file in (
    "kernel.jl",
    "soft_kernel.jl",
    "soft_reflected_kernel.jl",
    "mapped_first_kernel.jl",
    "mapped_second_kernel.jl",
    "mapped_first_reflected_kernel.jl",
    "mapped_second_reflected_kernel.jl",
    "low_first_kernel.jl",
    "low_second_kernel.jl",
    "low_first_reflected_kernel.jl",
    "low_second_reflected_kernel.jl",
)

    # Imports: packages and calculation modules

    include(joinpath(SFOUT, "kernels", file))
end

function gauss01(n)

    # Calculation

    ns = zeros(FT, n)
    ws = zeros(FT, n)
    for i in 1:((n+1)÷2)
        z = cos(PIVAL * (FT(i) - one(FT) / 4) / (FT(n) + one(FT) / 2))
        dp = zero(FT)
        for iteration in 1:100
            p0 = one(FT)
            p1 = z
            for j in 2:n
                p0, p1 = p1, ((2j - 1)*z*p1 - (j - 1) * p0) / j
            end
            dp = n * (z * p1 - p0) / (z * z - 1)
            zn = z - p1 / dp
            abs(zn - z) < 4eps(FT) && (z = zn; break)
            z = zn
        end
        w = one(FT) / ((1 - z * z)*dp*dp)
        ns[i] = (1 - z) / 2
        ns[n+1-i] = (1 + z) / 2
        ws[i] = w
        ws[n+1-i] = w
    end
    ns, ws
end

function li2neg(z)
    term = z
    value = z
    for n in 2:(4BITS+32)
        term*=z
        change = term / (n * n)
        value+=change
        abs(change) < eps(FT) * max(abs(value), eps(FT)) && return value
    end
    error("Dilog series did not converge")
end

function quarterjet(q)
    d = 4q - 1
    s = zero(q)
    sp = zero(q)
    spp = zero(q)
    for n in (length(QCOEF)-1):-1:0
        spp = spp * d + 2sp
        sp = sp * d + s
        s = s * d + QCOEF[n+1]
    end
    s, 4sp, 16spp
end

function masterjet(q)
    q > 0 || error("Positive Euclidean master argument required")
    abs(4q - 1) < one(q) / 4 && return quarterjet(q)
    s = if q < one(q) / 4
        a = sqrt(1 - 4q)
        rho = 4q / (1 + a)^2
        2 / a * (2li2neg(-rho)+PIVAL^2 / 6+log(rho)^2 / 2)
    else
        b = sqrt(4q - 1)
        theta = 2atan(inv(b))
        t2 = theta * theta
        # Cl_2(theta)=theta(1-log(theta))+sum exact positive Bernoulli terms.
        term = theta * t2
        cl = theta * (1 - log(theta))
        for cf in CLAUSEN
            change = cf * term
            cl+=change
            abs(change) < eps(FT) * max(abs(cl), eps(FT)) && break
            term*=t2
        end
        4cl / b
    end
    sp = (2s + 2log(q) / q) / (1 - 4q)
    spp = (6sp + 2(1 - log(q)) / q^2) / (1 - 4q)
    s, sp, spp
end

function largeaverages(q)
    # Uniformly convergent k=U/q expansion; beta_m=int U^m du.
    beta = one(q)
    invpow = one(q)
    hm = zero(q)
    h2 = one(q)
    jj = zero(q)
    l2 = zero(q)
    l3 = zero(q)
    l4 = zero(q)
    for m in 1:(4BITS+32)
        beta*=m / (oftype(q, 2) * (2m + 1))
        invpow/=q
        hm+=one(q) / m
        h2+=one(q) / (2m) + one(q) / (2m + 1)
        ll = 2hm - 2h2 - log(q)
        factor = beta * invpow
        dj = factor * (one(q) / (m * m) - ll / m)
        d2 = -factor * ll
        d3 = factor * (one(q) / 2 + (m - 1) * ll / 2)
        d4 = factor * ((oftype(q, 3) - 2m) / 6 - (m - 1)*(m - 2)*ll / 6)
        jj+=dj
        l2+=d2
        l3+=d3
        l4+=d4
        max(abs(dj), abs(d2), abs(d3), abs(d4)) <
        eps(FT) * max(abs(jj), abs(l2), abs(l3), abs(l4)) && break
    end
    jj, l2, l3, l4
end

function averaged(q)
    if q >= 1
        return largeaverages(q)
    end
    s, sp, spp = masterjet(q)
    l = log(q)
    jj = 4+2l+(1 - 4q) * s / 2
    l2 = q * s - l - 2
    l3 = q * s + q*q*sp / 2 - l / 2 - oftype(q, 3) / 2
    l4 = q * s+q*q*sp+q^3 * spp / 6 - l / 3 - oftype(q, 7) / 6
    jj, l2, l3, l4
end
function moments3(q)
    j, l2, l3, l4 = averaged(q)
    j - l2 - l3, l3 / q, (l2 - l3) / q^2
end
function moments4(q)
    j, l2, l3, l4 = averaged(q)
    j - l2 - l3 - l4, l4 / q, (l3 - l4) / q^2, (l2 - 2l3 + l4) / q^3
end

function raverages(q)
    if q >= 1
        # Simultaneously accumulate S and int(1-2U)R to avoid cancellation.
        beta = one(q)
        power = inv(q)
        hm = zero(q)
        h2 = one(q)
        ss = zero(q)
        weighted = zero(q)
        for m in 0:(4BITS+32)
            bn = beta * (m + 1) / (oftype(q, 2) * (2m + 3))
            psi = 2hm - 2h2
            psin = psi + 2one(q) / (m + 1) - 2one(q) / (2m + 2) - 2one(q) / (2m + 3)
            ds = power*beta*(log(q) - psi)
            dw = power * ((beta - 2bn) * log(q) - beta * psi + 2bn * psin)
            ss+=ds
            weighted+=dw
            max(abs(ds), abs(dw)) < eps(FT) * max(abs(ss), abs(weighted)) && break
            beta = bn
            power/=q
            hm+=one(q) / (m + 1)
            h2+=one(q) / (2m + 2) + one(q) / (2m + 3)
        end
        return ss, weighted
    end
    s, sp, spp = masterjet(q)
    s, (1 - 2q) * s+2log(q)+4
end

function dividedS(q, q0)
    d = q - q0
    d == 0 && return -masterjet(q0)[2]
    if abs(d) < oftype(q, 1) / 1000 * min(q, q0)
        # Taylor divided difference; avoid division of nearly equal master values.
        if abs(4q0 - 1) < one(q0) / 4
            d0 = 4q0 - 1
            total = zero(q)
            a = zero(q)
            b = zero(q)
            for n in (length(QCOEF)-1):-1:1
                # (P(d0+4d)-P(d0))/(4d), simultaneous Horner recurrence.
                a = a * (d0 + 4d) + b
                b = b * d0 + QCOEF[n+1]
            end
            return -4 * (a * (d0 + 4d) + b)
        end
        sn = masterjet(q0)[1]
        hh = zero(q)
        value = zero(q)
        pow = one(q)
        for n in 0:20
            sn = ((4n + 2) * sn + 2*(-one(q))^n*(log(q0) - hh) / q0^(n + 1)) / ((1 - 4q0) * (n + 1))
            change = sn * pow
            value-=change
            abs(change) < eps(FT) * max(abs(value), eps(FT)) && return value
            pow*=d
            hh+=one(q) / (n + 1)
        end
        return value
    end
    (raverages(q0)[1] - raverages(q)[1]) / d
end

function coeff22(r, c)
    h = 1+r * r+2r * c
    den = 9r^3*h*h
    ap = (1 - c * c) * (c * (1 + r^4) + 4r * (1 + r * r)) / den
    a1 = (c*(c * c - 4)*(1 + r^4) - r*(1 + 8c * c)*(1 + r * r) - 4c*r*r*(2 + c * c)) / den
    a2 = (3+4r * r+3r^4+(7c + 2c^3)*r*(1 + r * r)+8c*c*r*r) / (9r*r*h*h)
    ap, a1, a2
end
function kernel22(r, c, a, z)
    h = 1+r * r+2r * c
    h0 = a * (1 - a) + r*r*z*(1 - z)
    hh = h0 + 2r*c*a*z
    q = hh / h
    q0 = h0 / h
    ss, weighted = raverages(q)
    ap, a1, a2 = coeff22(r, c)
    (ap * weighted + a1*(1 - 4a * z)*ss) / h + 2a2*(2a - 1)*(2z - 1)*a*z*dividedS(q, q0) / (h * h)
end
function point22(v1, v2, v3, v4; map = "sine")
    r = v1
    theta = PIVAL * v2 / 2
    c = cos(theta)
    a = map == "sine" ? sin(PIVAL * v3 / 2)^2 : v3^2
    zz = map == "sine" ? sin(PIVAL * v4 / 2)^2 : v4^2
    ja = map == "sine" ? PIVAL*sin(PIVAL * v3 / 2)*cos(PIVAL * v3 / 2) : 2v3
    jz = map == "sine" ? PIVAL*sin(PIVAL * v4 / 2)*cos(PIVAL * v4 / 2) : 2v4
    z = (1 - a) * zz
    3r^3*sin(theta)^2*(1 - a)*ja*jz*(kernel22(r, c, a, z) + kernel22(r, -c, a, z))
end

function mappedvalues(which, a, b, x, y, zeta)
    if which == 1
        return a < one(a) / 2 ? mapped_first_polynomials13(a, b, x, y, zeta) :
               mapped_first_reflected_polynomials13(1 - a, b, x, y, zeta)
    end
    a < one(a) / 2 ? mapped_second_polynomials13(a, b, x, y, zeta) :
    mapped_second_reflected_polynomials13(1 - a, b, x, y, zeta)
end
function mapped13(which, a, b, y, zeta, q)
    im, i0, i1 = moments3(q)
    pref = which == 1 ? a*a*(1 - a)*b : (1 - a)^3*b*(1 - b)
    if y > 1
        xi = inv(y)
        zi = zeta / y
        wi = 1+xi+2zi
        qi = q / y
        # The bubble numerator has U*xi; after radial rescaling its master ratio
        # remains U/q, so the averaged moments retain the original q argument.
        g7, g8, g9 = mappedvalues(which, a, b, xi, one(xi), zi)
        return pref * (g7 * im+g8 * (i0 * y)+g9 * (i1*y*y)) / (12y * wi^4)
    end
    g7, g8, g9 = mappedvalues(which, a, b, one(y), y, zeta)
    pref * (g7 * im+g8 * i0+g9 * i1) / (12y^4 * (1+y+2zeta)^4)
end
function folded13(x, c, a, b)
    eta = sqrt(x)
    zeta = eta * c
    w = 1+x+2zeta
    bb = a * b
    b2 = (1 - a) * b
    q1 = a * (1 - a)+2bb*(1 - a)*zeta+bb*(1 - bb)*x
    q2 = a * (1 - a)+2a*b2*zeta+b2*(1 - b2)*x
    if x < one(x) / 4
        i11, i12, i13 = moments3(q1)
        i21, i22, i23 = moments3(q2)
        h11, h12, h13 =
            a < one(a) / 2 ? low_first_polynomials13(a, b, c, eta) :
            low_first_reflected_polynomials13(1 - a, b, c, eta)
        h21, h22, h23 =
            a < one(a) / 2 ? low_second_polynomials13(a, b, c, eta) :
            low_second_reflected_polynomials13(1 - a, b, c, eta)
        return (
            a*a*(1 - a)*b*(h11 * i11+h12 * i12+h13 * i13) +
            (1 - a)^3*b*(1 - b)*(h21 * i21+h22 * i22+h23 * i23)
        ) / (12eta^3 * w^4)
    end
    x * (mapped13(1, a, b, x, zeta, q1) + mapped13(2, a, b, w, -1 - zeta, q2))
end
function soft13(a, c)
    q = a * (1 - a)
    i0, i1, i2, i3 = moments4(q)
    h0, h1, h2, h3 =
        a < one(a) / 2 ? soft_polynomials13(a, c) : soft_reflected_polynomials13(1 - a, c)
    h0 * i0+h1 * i1+h2 * i2+h3 * i3
end
function point13(v1, v2, v3, bn, bw)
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
    ajac * (
        v1 / 2*2sin(PIVAL * v2 / 2)^2*low +
        inv((1 - v1)^2)*(2 / PIVAL)*(1 - cmin)*sqrt(1 - chi * chi)*high
    )
end

function integrate(which, n, nb; map = "sine")
    ns, ws = gauss01(n)
    bn, bw = gauss01(nb)
    total = zero(FT)
    comp = zero(FT)
    peak = zero(FT)
    for i in 1:n, j in 1:n, k in 1:n
        localpart = zero(FT)
        if which == 13
            f = point13(ns[i], ns[j], ns[k], bn, bw)
            localpart = f
            peak = max(peak, abs(f))
        else
            for l in 1:n
                f = point22(ns[i], ns[j], ns[k], ns[l]; map = map)
                localpart+=ws[l] * f
                peak = max(peak, abs(f))
            end
        end
        value = ws[i]*ws[j]*ws[k]*localpart - comp
        new = total + value
        comp = (new - total) - value
        total = new
    end
    Dict(
        "estimate" => string(total),
        "maximum_absolute_integrand" => string(peak),
        "order" => n,
        "inner_B_order" => which == 13 ? nb : 0,
        "dimension" => 4,
        "endpoint_map" => map,
    )
end
function main()
    mode = isempty(ARGS) ? "check" : ARGS[1]
    mode == "check" && return
    which = parse(Int, mode)
    n = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 12
    nb = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 2n
    map = length(ARGS) > 4 ? ARGS[5] : "sine"
    elapsed = @elapsed result = integrate(which, n, nb; map = map)
    result["bits"] = BITS
    result["Julia_version"] = string(VERSION)
    result["elapsed_seconds"] = elapsed
    result["all_nodes_weights_constants_generated_at_working_precision"] = true
    result["historical_accepted_results_overwritten"] = false
    path = joinpath(SFOUT, "I$(which)_$(BITS)_$(n)_$(nb)_$(map).toml")

    # Exports: computed records

    open(path, "w") do io

        # Exports: computed records

        TOML.print(io, result)
    end
    println("I$which = ", result["estimate"], "; seconds=", elapsed)
end
abspath(PROGRAM_FILE) == (@__FILE__) && main()
