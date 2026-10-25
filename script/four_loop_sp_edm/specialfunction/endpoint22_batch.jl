# Compatibility entry for the original MODE BITS config.toml invocation.
# New callers may use endpoint22.jl batch BITS config.toml.
include(joinpath(@__DIR__, "endpoint22.jl"))
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    length(ARGS) == 3 || error("Usage: endpoint22_batch.jl batch BITS config.toml")
    main_endpoint22_batch(ARGS[3])
end
