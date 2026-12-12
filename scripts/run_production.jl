# Compatibility entry point. MAX_STEPS remains an absolute step limit.
# Only managed runs can resume. Legacy checkpoint files stay untouched.
using TOML
function main(args)
    1 <= length(args) <= 5 || error("usage: run_production.jl OUT [MAX_STEPS WALL_H CK_EVERY SNAP_EVERY]")
    out = abspath(args[1])
    total = parse(Int,get(args,2,"200000"))
    wall = parse(Float64,get(args,3,"1e9")) * 3600
    every,snap = get(args,4,"100"),get(args,5,"10")
    latest = joinpath(out,"latest.toml")
    resume = isfile(latest)
    steps = resume ? max(0,total-TOML.parsefile(latest)["step"]) : total
    cli = joinpath(@__DIR__,"..","bin","titan")
    op = resume ? ["resume",out] : ["run","abn02","--out",out]
    withenv("JULIA_NUM_THREADS"=>string(Threads.nthreads())) do
        run(`$cli $op --steps $steps --wall $wall --every $every --snap $snap`)
    end
end
main(ARGS)
