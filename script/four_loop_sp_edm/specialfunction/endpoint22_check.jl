# Imports: new endpoint driver and the retained, independently audited master kernel.
include("endpoint22.jl")

# Calculation: validate map measures and the complete paired physical kernel.
rows = Dict[]
nodes, weights = gauss01(32)
for kind in ("linear", "sine", "korobov2", "korobov3")
    for degree in 0:3
        value = sum(weights[i] * endpoint_map22(nodes[i], kind)[3] * endpoint_map22(nodes[i], kind)[1]^degree for i in eachindex(nodes))
        push!(rows, Dict("kind" => "map_measure", "map" => kind, "degree" => degree,
            "scaled_error" => string(abs(value - one(FT) / (degree + 1)))))
    end
end

points = (
    ("0.2", "0.3", "0.4", "0.6"),
    ("0.8", "0.2", "0.5", "0.9"),
    ("0.99", "0.01", "0.4", "0.99"),
    ("0.999999", "0.0001", "0.5", "0.99999"),
    ("0.0001", "0.4", "0.0001", "0.8"),
)
for point in points
    r, t, a, b = parse.(FT, point)
    theta = PIVAL * t / 2
    c = cos(theta)
    z = (1 - a) * b
    expected = 3r^3 * sin(theta)^2 * (1 - a) * (kernel22(r, c, a, z) + kernel22(r, -c, a, z))
    got = paired22(geometry22(r, 1 - r, t), a, 1 - a, b, 1 - b)
    push!(rows, Dict("kind" => "paired_kernel", "point" => collect(point),
        "scaled_error" => string(abs(got - expected) / max(one(FT), abs(expected)))))
end
passed = all(parse(BigFloat, row["scaled_error"]) < big"1e-25" for row in rows)
record = Dict(
    "all_passed" => passed, "bits" => BITS, "checks" => rows,
    "scope" => "Endpoint map measures and algebraically stabilized full paired I22 kernel; not a quadrature error bound",
)

# Exports: validation is separate from the production integration driver.
mkpath(OUT22_ENDPOINT)
open(joinpath(OUT22_ENDPOINT, "kernel_checks_$(BITS).toml"), "w") do io
    TOML.print(io, record; sorted = true)
end
println("Endpoint22 kernel checks: ", passed, "; maximum scaled discrepancy=",
    maximum(parse.(BigFloat, getindex.(rows, "scaled_error"))))
passed || exit(2)
