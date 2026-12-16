# Reconstruct the two missing molecular ions only at the original z=19 epoch.
# The moving solver carries both species from there, including across restarts.
include("ion_clock.jl")

function origin_seed(root,tables)
    pin=joinpath(RESTART,"../../../startup/prefix.sha256")
    verify_cloud_inputs(root,pin,0,0)
    path=joinpath(root,"ck/ck_000000000.h5")
    st,cfg=Titan.load_checkpoint(path)
    @assert st.step==0 && iszero(st.time) && iszero(st.time_lo) && all(iszero,st.w)
    @assert st.dt>0 && st.ngroups==6 && cfg.microphysics.include_deuterium
    continuum,field,cfg,data,hydro,initial=transport_seed((;st,cfg),root,tables)
    base=Moving.model(hydro,continuum)
    zero_ions=merge(field,initial)
    # Hold the supplied slow species, density, temperature and continuum
    # fixed. Rebuild columns and the EOS after adjusting free H and e.
    gas=map(base.cells,initial.gas) do x,s
        merge(s,(z=steady_ion_inventory(x),))
    end
    cols=Flow.columns(gas,diff(st.r))
    for (k,s) in enumerate(gas)
        eos=properties(base.cells[k],cols[k][1:3],s.z,s.T,s.totals[4]*s.rho;neutral_reference=true)
        gas[k]=merge(s,eos)
    end
    balanced=merge(zero_ions,(;gas))
    contract=clock_contract(root,root,0,0.1;inputs=())
    contract["inputs"]=[Experiment.digest(path),Experiment.digest(joinpath(root,"config.toml"))]
    contract["source_contract"]=Experiment.digest(pin)
    contract["driver"]["ion_origin"]=Experiment.digest(@__FILE__)
    contract["inventory"]="conditional at fixed proton abundance"
    (;base,zero_ions,balanced,cfg,data,contract,st.dt)
end

function first_intervals(a,out)
    mkdir(out)
    for (name,initial) in (("zero",a.zero_ions),("balanced",a.balanced)), N in (1,2,4)
        state=initial
        folder=joinpath(out,"$name-$N")
        save_initial(folder,a.base,state)
        lines=Lines.H2Coupling(a.data,length(a.base.mass))
        held=zeros(length(a.base.mass))
        for i in 1:N
            key=(n=0,i=i,N=N,dt=a.dt/N)
            state,held=moving_attempt(folder,key,a.base,state,lines,a.cfg,held)
        end
        println((;name,N,T=state.gas[1].T,u=state.u[2]))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (3,4,5) || error("Expected ORIGINAL TABLES NEW_OUT [SECONDS [PRIOR]]")
    run=origin_seed(ARGS[1],ARGS[2])
    if length(ARGS)==3
        first_intervals(run,ARGS[3])
    else
        evolve_clock(run.base,run.balanced,run.cfg,run.data,run.contract,ARGS[3],
                     parse(Float64,ARGS[4]),ARGS[5:end]...)
    end
end
