# Process-local rerun. Preserve every acceptance check, including the gas gate.
include("native_surface_window.jl")
include("../scripts/cloud_group_trial.jl")
using Titan.Trbdf2: _held_gas_closed

const active_trial = Ref(false)
function try_closure!(st,old,nk,cfg,bc,L,dt,theta,sc,scale,weight,trace,tol,cap,tr,dmax,it)
    gate(s) = _held_gas_closed(s[:residual],s[:rad_therm],s[:dm],s[:cs],L,dt,tol)
    test_groups!(st,old,nk,cfg,bc,L,dt,theta,sc,scale,weight,trace,
                 tol,cap,tr,dmax,it,false;gate)
end

function instrument_closure()
    file=joinpath(pkgdir(Titan),"src","solver","NewtonKrylov.jl")
    @assert Experiment.digest(file)=="d4c8e4f69629a15c9d193895eb62b9e161a439335c2154c70973e242ca71402c"
    src=join(readlines(file)[292:1182],"\n")
    normal="return (converged = true, niters = it, dmax = (qs_conv"
    @assert count(normal,src)==1
    hook="""
        if Main.active_trial[] && step_conv && u_grid_prescribed===nothing
            w_fin,tr_f,dmax_acc=Main.try_closure!(st,old,nk,cfg,bc,L,dt,θ,sc_it,
                row_mer,w_fin,trace_x_weight,tol,tr_cap,tr_f,dmax_acc,it)
        end
        """
    Base.include_string(Titan.NewtonKrylov,replace(src,normal=>hook*normal),file)
end

function compare_closure(lit,root,out,start,stop)
    mkdir(out)
    for name in ("capped","corrected")
        active_trial[]=name=="corrected"
        dir=joinpath(out,name)
        refine_window(lit,root,dir,start,stop,35,active_trial[] ? [1,2] : [1];control=false)
        for row in corrections
            Experiment.append_row(joinpath(dir,"corrections.csv"),row)
        end
    end
end

function adaptive_closure(lit,root,out,start,stop,replay=nothing)
    active_trial[]=true
    direct=replay===nothing
    refine_window(lit,root,out,start,stop,35,direct ? [1] : [2];control=false,final_only=direct,replay)
    for row in corrections
        Experiment.append_row(joinpath(out,"corrections.csv"),row)
    end
end

adaptive=first(ARGS)=="--adaptive"
half=first(ARGS)=="--halve"
args=adaptive || half ? ARGS[2:end] : ARGS
length(args)==(half ? 6 : 5) || error("Expected [--adaptive | --halve] TABLES SLICE NEW_OUTPUT START STOP [ADAPTIVE]")
instrument_closure()
Base.invokelatest(adaptive || half ? adaptive_closure : compare_closure,
                  args[1:3]...,parse.(Int,args[4:5])...,args[6:end]...)
