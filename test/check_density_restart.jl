# Rebuild the solver workspace after two quarter steps in a fresh
# process. Require both remaining checkpoints to reproduce exactly.
include("hot_envelope.jl")
function resume_density(lit,root,trial,out)
    source = joinpath(trial,"4")
    file(i) = joinpath(source,"trial-$i.h5")
    initial,cfg = load_checkpoint(file(708))
    @assert cfg.hydro.compensated_density && any(!iszero,initial.rho_lo)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    goals = [_clock(first(load_checkpoint(file(i)))) for i in 709:710]
    mkdir(out)
    advance_window(lit,root,out,initial,cfg,bc,goals,_->false;record_thermal=true)
    for i in 709:710
        @assert isequal(load_checkpoint(file(i)),load_checkpoint(joinpath(out,"trial-$i.h5")))
    end
    for name in ("sequence.csv","radiation.csv")
        before = readlines(joinpath(source,name))
        after = readlines(joinpath(out,name))
        @assert length(before)==5 && length(after)==3 && before[1]==after[1]
        # A fresh H2Coupling starts with last=nothing. The first
        # predictor must compute the field the uninterrupted path reuses.
        for (j,(x,y)) in enumerate(zip(before[4:5],after[2:3]))
            a,b = split(x,','),split(y,',')
            names = split(before[1],',')
            @assert length(a)==length(b)==length(names)
            if name=="sequence.csv"
                for (key,change) in (("goal",-2),("transfers",Int(j==1)),("reuses",-Int(j==1)))
                    k = only(findall(==(key),names))
                    @assert parse(Int,b[k])==parse(Int,a[k])+change
                    key=="goal" && @assert parse(Int,b[k])==j
                    b[k]=a[k]
                end
            end
            @assert a==b
        end
    end
    println("States, physics and iterations match. One H₂ cache hit became a fresh transfer.")
end
@assert Base.isprecompiled(Base.PkgId(Titan)) && Threads.nthreads()==BLAS.get_num_threads()==1
resume_density(ARGS...)
