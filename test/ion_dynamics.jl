include("ion_flow.jl")
include(joinpath(dirname(Base.active_project()),"scripts/reacting_shells.jl"))
include(joinpath(dirname(Base.active_project()),"scripts/reacting_dynamics.jl"))
import .ReactingDynamics as Dyn
import .ReactingShells as RS

function model_setup(root,sample)
    file=joinpath(root,"boundary.toml")
    @assert Experiment.digest(file)==TOML.parsefile(joinpath(RESTART,"contract.toml"))["run"]["boundary.toml"]
    bc=Experiment.read_boundary(file)
    cells,gas=flow_init(sample)
    (;st,cfg)=sample
    r=copy(st.r)
    u=copy(st.u)
    @assert iszero(r[1]) && abs(u[1])<floatmin() && u[end]==bc.u_outer
    u[1]=0.
    mass=[g.rho*RS.volume(r[k],r[k+1]) for (k,g) in enumerate(gas)]
    dual=(mass[1:end-1]+mass[2:end])/2
    model=(;cells,mass,dual,enclosed=[0.;cumsum(mass)],cfg.hydro,halo=bc.ext_halo,outer=bc.u_outer)
    model,(;r,u,gas)
end

function profile(out,key,state,shells=nothing)
    for (k,s) in enumerate(state.gas)
        a=isnothing(shells) ? nothing : shells[k]
        rate=isnothing(a) ? (;heat=0.,dv=0.,lo=0.,hi=0.,defect=0.) :
            (;a.heat,a.dv,a.lo,a.hi,a.defect)
        Experiment.append_row(joinpath(out,"profile.csv"),(;key...,k,r=state.r[k+1],u=state.u[k+1],
            s.rho,s.T,s.pressure,s.energy,rate...,NamedTuple{TR.SPECIES}(Tuple(s.z))...))
    end
end

function evolution(model,initial,samples,out,N)
    mkdir(out)
    state=initial
    profile(out,(;step=292,i=0,N,dt=0.),state)
    for j in 2:length(samples)
        a,b=samples[j-1].st,samples[j].st
        dt=b.dt/N
        for i in 1:N
            fields=[(1-i/N)*a.E[:,k]+(i/N)*b.E[:,k] for k in 1:a.nz]
            key=(;step=291+j,i,N,dt)
            t=@elapsed result=Dyn.step(model,state,fields,dt)
            state=result.state
            profile(out,key,state,result.shells)
            summary=(;key...,result.error,result.iter,result.builds,central_T=state.gas[1].T,
                u=state.u[2],rad=state.r[2],heat=sum(s.heat for s in result.shells))
            Experiment.append_row(joinpath(out,"steps.csv"),summary)
            println((;summary...,t))
            flush(stdout)
        end
    end
end

function drive(series,root,out,last,levels)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 293<=last<=303
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    samples=[native_trial(series,n,contract) for n in 292:last]
    model,initial=model_setup(root,first(samples))
    for N in levels
        evolution(model,initial,samples,joinpath(out,string(N)),N)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && drive(ARGS[1:3]...,parse(Int,ARGS[4]),parse.(Int,ARGS[5:end]))
