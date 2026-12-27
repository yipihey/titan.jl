include(abspath("scripts/graded_ledger.jl"))
include("split.jl")
include("balance.jl")

function defects(s,t,idx,cfg,bc)
    old,new = Rays.disk(s.r),Rays.disk(t.r)
    ratios = zeros(length(old.length))
    parent = searchsortedlast.(Ref(s.r),t.r[1:end-1])
    for ray in 1:t.nz,k in ray:t.nz
        i = old.offset[parent[ray]]+parent[k]
        j = new.offset[ray]+k
        ratios[i] += new.area[ray]*new.length[j]/(old.area[parent[ray]]*old.length[i])
        @assert t.ir_history[j,:]==s.ir_history[i,:]
    end
    function moments(x,g)
        f = Rays.field(g,x.ir_history)
        Rays.moments!(f,g)
        f.energy
    end
    e,h = moments(s,old),moments(t,new)
    mass = momentum = angular = local_ir = 0.
    for k in 1:s.nz
        js = idx[k]:idx[k+1]-1
        dm = new.volume[js].*t.rho[js]
        m = old.volume[k]*s.rho[k]
        mass = max(mass,abs(sum(dm)/m-1))
        p = sum(dm.*(t.u[js].+t.u[js.+1]))/m
        momentum = max(momentum,abs(p-s.u[k]-s.u[k+1]))
        angular = max(angular,abs(sum(new.volume[js].*h[js])/old.volume[k]-e[k]))
        local_ir = max(local_ir,maximum(abs.((h[js].-e[k]).-(t.E[1,js].-s.E[1,k])))/s.E[1,k])
    end
    a,b = (_energy_components(x,cfg,bc.ext_halo) for x in (s,t))
    delta = map((x,y)->Float64(y-x),a,b)
    (;mass,momentum,angular,local_ir,volume=maximum(abs.(ratios.-1)),delta...)
end

function audit(lit,root,fine,out,steps;balanced=false)
    (;cfg,bc) = Experiment.restore(root)
    replay_tables(lit,cfg)
    ref,c = load_checkpoint(joinpath(fine,"ck","ck_000000000.h5"))
    @assert cfg==c
    mkdir(out)
    for step in steps
        s,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        @assert c==cfg && s.step==step
        same,_ = refine_cloud(s,cfg,s.r)
        @assert isequal(same,s)
        t,idx = refine_cloud(s,cfg,ref.r)
        balanced && balance!(s,t,idx,cfg,bc)
        Experiment.check_layout(t,cfg)
        report = defects(s,t,idx,cfg,bc)
        file = joinpath(out,"split-$step.h5")
        save_checkpoint(file,t,cfg)
        restored,c = load_checkpoint(file)
        @assert isequal(restored,t) && c==cfg
        Experiment.append_row(joinpath(out,"defects.csv"),(;step,report...))
        println(step," ",report)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    balanced = last(ARGS)=="--balance"
    balanced && pop!(ARGS)
    audit(ARGS[1:4]...,parse.(Int,ARGS[5:end]);balanced)
end
