# Compatibility entry; implementation is shared by the stable I13 checks.
include(joinpath(@__DIR__, "finite13_stable_precision_check.jl"))
abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_stable_checks(["mapped"])
