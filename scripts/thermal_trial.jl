# Isolated one-step experiment from a verified mixed checkpoint.
# The first-stage group energy and its frozen positivity slope use
# exactly the same interpolation. Leave IR and the BDF stage intact.
using Titan
import Titan.Trbdf2 as ThermalTR
include("thermal_midpoint.jl")
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl" && length(ARGS)==7
@assert Threads.nthreads()==1
const thermal_shells=Bool[]
const thermal_start=Float64[]
const thermal_edges=Float64[]
const thermal_checks=Ref(0)

function trial_read(path::String,cfg,initial,contract)
    packet=invoke(trial_read,NTuple{4,Any},path,cfg,initial,contract)
    st=packet[1]
    @assert st.step+1==parse(Int,ARGS[6]) && isempty(thermal_shells)
    # Freeze the existing thermal classification at the old state and
    # proposed first-stage duration for this experiment, including retries.
    sc=ThermalTR.compute_scales(st,cfg;dt=ThermalTR.GAMMA*st.dt_next)
    append!(thermal_shells,sc.rad_therm)
    append!(thermal_start,st.T)
    append!(thermal_edges,cfg.radiation.edges_ev)
    @assert any(thermal_shells)
    for name in ("thermal_midpoint.jl","thermal_trial.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract["thermal_parent"]=Experiment.digest(joinpath(path,"stream.h5"))
    packet
end

const thermal_key="for g in 1:ng\n                Eθ[g, k] = θ * En[g, k] + (1.0 - θ) * old.E[g, k]\n            end"
const thermal_rule="""
            if θ==0.5 && Main.thermal_shells[k]
                weights=Main.planck_weights(old.T[k],Tn[k],cfg.radiation.edges_ev)
                for g in 1:ng
                    wtime=weights[g]
                    Eθ[g,k]=wtime*En[g,k]+(1.0-wtime)*old.E[g,k]
                end
            else
                $thermal_key
            end"""

function load_fragment(name::String,src)
    if name=="stream_mixed_probe.jl"
        hook="Base.include_string(Titan.Residuals,replace(rows,"
        src=amend(src,hook=>"""
            rows=Main.amend(rows,Main.thermal_key=>Main.thermal_rule)
            """*hook)
    end
    invoke(load_fragment,Tuple{Any,Any},name,src)
end

function ThermalTR._midpoint_defect(st,L,dt::Float64,rows,dm,cs,kap)
    # The guard evaluates the energy row at zero endpoint energy with
    # emission and transport frozen. Its reference slope has a factor 1/2.
    # Supply the corresponding weighted coefficient only to this guard.
    adjusted=copy(kap)
    thermal_checks[]+=1
    open(joinpath(ARGS[7],"weights.csv"),"a") do io
        thermal_checks[]==1 && println(io,"call,tr_dt,shell,thermal,group,t0,t1,weight")
        for k in 1:st.nz
            a=thermal_start[k]
            b=st.T[k]
            active=thermal_shells[k]
            w=active ? planck_weights(a,b,thermal_edges) : fill(0.5,L.ng)
            for g in 2:L.ng
                adjusted[g,k]*=2*w[g]
                println(io,join((thermal_checks[],dt,k,active,g,a,b,w[g]),','))
            end
        end
    end
    invoke(ThermalTR._midpoint_defect,NTuple{7,Any},st,L,dt,rows,dm,cs,adjusted)
end
