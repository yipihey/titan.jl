# Fast single-process batched test runner for Titan.jl v2.
# Delegates directly to `test/runtests.jl` with `--fast` by default (running Phase 0 Gates +
# the 12 core verification suites in isolated anonymous `Module`s inside one Julia process),
# or forwards any explicit CLI arguments (including `--all` for the full 50-suite regression set).
#
# Usage:
#   julia --startup-file=no --project=. -t 4 test/run_fast.jl
#   julia --startup-file=no --project=. -t 4 test/run_fast.jl --all
#   julia --startup-file=no --project=. -t 4 test/run_fast.jl test_phase1.jl test_cr_atom.jl

if isempty(ARGS)
    push!(ARGS, "--fast")
end
include(joinpath(@__DIR__, "runtests.jl"))
