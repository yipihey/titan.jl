# Diagnostic only. Change a single mass flux expression in an isolated Julia
# process. The same method supplies the ordinary and ForwardDiff evaluations.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("isotope_arithmetic.jl")
using LinearAlgebra: BLAS
using ForwardDiff: value

const inverse_area_trial = Ref(false)

@inline function inverse_area_density(d,r,v,j,n)
    i = value(v)>=0 ? j-1 : j
    (i==1 || i==n) && return d[i]
    left,right = d[i]-d[i-1],d[i+1]-d[i]
    ((value(left)>0 && value(right)>0) || (value(left)<0 && value(right)<0)) || return d[i]
    mean_x(k) = -3/(r[k]^2+r[k]*r[k+1]+r[k+1]^2)
    x = mean_x(i)
    low,high = -1/r[i]^2,-1/r[i+1]^2
    a,b = left/(x-mean_x(i-1)),right/(mean_x(i+1)-x)
    slope = 2*a*(b/(a+b))
    for limit in (left/(x-low),right/(high-x))
        abs(value(limit))<abs(value(slope)) && (slope=limit)
    end
    d[i]+slope*((j==i ? low : high)-x)
end

function install_density()
    original = "vanleer_face(dθ, rθ, rcθ, ur[j], j, nz)"
    trial = "Main.inverse_area_density(dθ,rθ,ur[j],j,nz)"
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",),
        "@noinline function _residual_core!(",
        [original=>"Main.inverse_area_trial[] ? $trial : $original"])
end

function replay_density(lit,root,out,step)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,step-1:step)
    start = archived_cloud_state(root,cfg,step-1)
    @assert cfg.hydro.compatible_gravity_work && cfg.mesh.geometry===:spherical
    @assert cfg.mesh.mode===:eulerian && cfg.mesh.regular_centre && start.r[1]==0
    @assert Titan.State.clock_after(_clock(start)...,stop.dt)==_clock(stop)
    mkdir(out)
    for (name,trial,bins) in (("control",false,1),("area",true,1),
                              ("half",true,2),("reference",false,2))
        inverse_area_trial[] = trial
        dir = mkdir(joinpath(out,name))
        goals = [Titan.State.clock_after(_clock(start)...,stop.dt*i/bins) for i in 1:bins]
        @assert last(goals)==_clock(stop)
        record(mid,b,L,lines,res,budget) = save_checkpoint(joinpath(dir,"tr-$(b.step).h5"),mid,cfg)
        s = copy(start)
        advance_window(lit,root,dir,s,cfg,bc,goals,_->name=="control";observe_stage=record)
        @assert _clock(s)==_clock(stop)
        println("Finished ",name)
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,step-1:step)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    install_density()
    Base.invokelatest(replay_density,ARGS[1:3]...,parse(Int,ARGS[4]))
end
