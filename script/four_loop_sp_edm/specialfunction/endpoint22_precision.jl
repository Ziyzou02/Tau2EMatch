# Imports: separately typed Float64 and 192-bit implementations and quadrature nodes.
module Machine22
include("endpoint22.jl")
end
ARGS[2] = "192"
module Reference22
include("endpoint22.jl")
end
using TOML

# Calculation: compare the weighted nodes of the actual refined endpoint rules.
function weighted_node22(engine, rules, indices)
    r, rm, wr = rules[1][indices[1]]
    t, tm, wc = rules[2][indices[2]]
    a, am, wa = rules[3][indices[3]]
    b, bm, wb = rules[4][indices[4]]
    wr * wc * wa * wb * engine.paired22(engine.geometry22(r, rm, t), a, am, b, bm)
end
rows = Dict[]
for n in (64, 128), inner_map in ("korobov2", "korobov3")
    maps = ("sine", "sine", inner_map, inner_map)
    ordinary = [Machine22.endpoint_rule22(n, map) for map in maps]
    reference = [Reference22.endpoint_rule22(n, map) for map in maps]
    largest = big"0"
    total = big"0"
    count = 0
    for i in (1, n ÷ 2, n - 1, n), j in (1, 2, n ÷ 2, n), k in (1, n ÷ 2, n), l in (1, n ÷ 2, n)
        indices = (i, j, k, l)
        got = weighted_node22(Machine22, ordinary, indices)
        expected = weighted_node22(Reference22, reference, indices)
        change = abs(BigFloat(got) - expected)
        largest = max(largest, change)
        total += change
        count += 1
    end
    push!(rows, Dict("order" => n, "inner_map" => inner_map, "sampled_nodes" => count,
        "maximum_absolute_weighted_difference" => string(largest),
        "sum_absolute_sampled_differences" => string(total)))
end
passed = all(parse(BigFloat, row["sum_absolute_sampled_differences"]) < big"1e-10" for row in rows)
record = Dict(
    "all_passed" => passed, "reference_bits" => 192, "checks" => rows,
    "scope" => "Independent Float64/192-bit nodes, weights and full paired kernels at regular and extreme endpoint samples; not a global roundoff bound",
)

# Exports: arithmetic diagnostics are separate from the quadrature-convergence audit.
open(joinpath(Reference22.OUT22_ENDPOINT, "precision_checks.toml"), "w") do io
    TOML.print(io, record; sorted = true)
end
println("Endpoint22 arithmetic checks: ", passed)
for row in rows
    println(row["order"], " ", row["inner_map"], " sum sampled changes=", row["sum_absolute_sampled_differences"])
end
passed || exit(2)
