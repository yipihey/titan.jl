# Measure the raw energy rows before and after the existing diagonal correction.
include("native_retry_trace.jl")
include("direct_thermal.jl")
using LinearAlgebra: BLAS
using Serialization: serialize
const gates=NamedTuple[]
const cache=Ref(false)

function store_trial(st,trial,old,cfg,bc,L,dt,theta,before,after,mask,status,check)
    # Temporary process-local input for residual probes, never a restart.
    serialize(joinpath(ARGS[3],"call-$(calls[]).jls"),
              (;st,trial,old,cfg,bc,L,dt,theta,mask,status,check,
               raw=before[:residual],corrected=after[:residual]))
end

function measure_gate(st,s,L,dt,theta,tol,phase,change)
    @assert L.ng==6
    rows=s[:residual]
    for k in 1:st.nz
        off=(k-1)*L.neqn
        group(g)=rows[off+Titan.Residuals.idx_E(L,g)]
        combined=s[:rad_therm][k]
        gas=rows[off+L.it]
        if combined
            gas-=sum(group(g) for g in 1:L.ng)
        end
        acoustic=s[:dm][k]*s[:cs][k]^2
        push!(gates,(;call=calls[],dt,theta,tol,phase,change,k,combined,acoustic,
                       temperature=rows[off+L.it],gas,closed=abs(gas)*dt<=tol*acoustic,
                       (Symbol("row",g)=>group(g) for g in 1:L.ng)...,
                       (Symbol("E",g)=>st.E[g,k] for g in 1:L.ng)...))
    end
end

function observe_gates(root;direct=false)
    file,src=source_function(root,"solver/ThermalClosure.jl","_correct_thermal_groups!";
        supported=("8e0efd59af4eb7fd03f04ce775999258caee0338d82ed0072536bfc63a9dbcad",
                   "3781736b3a87e0f8407e20d9e3f8bea76990de595ab46bed8eaad3fd6e7c58dc"))
    direct && ((file,src)=direct_thermal_source())
    for (marker,point) in (("check.combined==before","st,before,L,dt,θ,tol,:before,0."),
                           ("after[:rad_therm]==","trial,after,L,dt,θ,tol,:after,change"))
        @assert count(marker,src)==1
        src=replace(src,marker=>"Main.measure_gate("*point*")\n    "*marker)
    end
    if cache[]
        point="after[:rad_therm]=="
        @assert count(point,src)==1
        src=replace(src,point=>"Main.store_trial(st,trial,old,cfg,bc,L,dt,θ,before,after,nk.floor_mask,status,check)\n    "*point)
    end
    Base.include_string(Titan.Trbdf2,src,file)
end

function capture(root,lit,out,step,cap="Inf")
    execute(root,lit,out,step,cap)
    if isempty(gates)
        @assert Experiment.TOML.parsefile(joinpath(out,"status.toml"))["thermal_trials_this_process"]==0
        return
    end
    open(joinpath(out,"gates.csv"),"w") do io
        println(io,join(keys(first(gates)),","))
        for row in gates
            println(io,join(values(row),","))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    direct=first(ARGS)=="--direct"
    direct && popfirst!(ARGS)
    cache[]=first(ARGS)=="--store-trials"
    cache[] && popfirst!(ARGS)
    install_observer(ARGS[1];transform=trace)
    observe_gates(ARGS[1];direct)
    Base.invokelatest(capture,ARGS...)
end
