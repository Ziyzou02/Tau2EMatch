# Direct radial and folded kernels used by specialfunction/check.jl.
const ROOT13 = normpath(joinpath(@__DIR__, "..", ".."))
const OUT13 = joinpath(ROOT13, "numer_out", "four_loop_sp_edm", "finite13")

# Imports: packages and calculation modules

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
