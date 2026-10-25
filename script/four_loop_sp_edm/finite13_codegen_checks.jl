# Imports and exports are marked at their execution points; no statement is reordered.

# Imports: packages and calculation modules


using TOML

# Calculation

const ROOTCG13 = normpath(joinpath(@__DIR__, "..", ".."))
const OUTCG13 = joinpath(ROOTCG13, "numer_out", "four_loop_sp_edm", "finite13")
data = TOML.parsefile(joinpath(OUTCG13, "exact_codegen_cases.toml"))
for f in unique([c["file"] for c in data["cases"]])

    # Imports: packages and calculation modules

    include(joinpath(OUTCG13, f))
end
rational13(s) = begin

    # Calculation

    t = split(s, "/")
    parse(BigInt, t[1])//parse(BigInt, t[2])
end
function main_codegen13()
    rows = []
    checked = 0
    passed = true
    for c in data["cases"]
        args = [rational13(s) for s in c["args"]]
        expected = [rational13(s) for s in c["expected"]]
        values = collect(getfield(Main, Symbol(c["name"]))(args...))
        exact = values == expected
        checked+=length(expected)
        passed &= exact
        push!(
            rows,
            Dict(
                "helper" => c["name"],
                "exact_values_match" => exact,
                "coefficient_values_checked" => length(expected),
            ),
        )
    end
    result = Dict(
        "AllPassed" => passed,
        "ExactRationalPointCases" => length(rows),
        "ExactCoefficientValuesChecked" => checked,
        "Checks" => rows,
        "Julia_version" => string(VERSION),
        "arithmetic" => "Exact BigInt rational; no floating point",
    )

    # Exports: computed records

    open(joinpath(OUTCG13, "codegen_exact_checks.toml"), "w") do io

        # Exports: computed records

        TOML.print(io, result)
    end

    # Calculation

    jsonpairs = String[]
    for key in (
        "AllPassed",
        "ExactRationalPointCases",
        "ExactCoefficientValuesChecked",
        "Julia_version",
        "arithmetic",
    )

        # Calculation

        value = result[key]
        literal = value isa String ? repr(value) : string(value)
        push!(jsonpairs, repr(key)*":"*literal)
    end

    # Exports: computed records

    write(joinpath(OUTCG13, "codegen_exact_checks.json"), "{"*join(jsonpairs, ",")*"}\n")
    println(
        "Finite13 exact AST-codegen checks: $checked values across $(length(rows)) cases, AllPassed=$passed",
    )
    passed || exit(2)
end
main_codegen13()
