import Titan

function compare_population_replays(out,prototype)
    checkpoint(parts...) = Titan.load_checkpoint(joinpath(out,parts...))
    integrated,cfg = checkpoint("straight","trial-347.h5")
    reference,base = checkpoint("prototype","both","trial-347.h5")
    old,thermal = checkpoint("original","both","trial-347.h5")
    example,external = Titan.load_checkpoint(prototype)
    @assert cfg.solver.h2_local_start && !base.solver.h2_local_start
    @assert base==thermal==external
    @assert integrated.step==reference.step==old.step==example.step==347
    @assert isequal(integrated,reference) && isequal(reference,old)
    println("Both thermal corrections agree exactly in this build")
    println("Same thermal correction across builds identical = ",isequal(old,example))
    left,lcfg = checkpoint("straight","trial-348.h5")
    right,rcfg = checkpoint("restart","trial-348.h5")
    @assert cfg==lcfg==rcfg && left.step==right.step==348 && isequal(left,right)
end

if abspath(PROGRAM_FILE)==@__FILE__
    compare_population_replays(ARGS...)
end
