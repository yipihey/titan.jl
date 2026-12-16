# Eulerian replay. Only shell masses, fixed radii and prescribed continuum
# are read after initialization. A steady reservoir feeds the outer face.
include("ion_thermal.jl")
include(joinpath(dirname(Base.active_project()),"scripts/reacting_flow.jl"))
import .ReactingFlow as Flow
using StaticArrays: SVector

function flow_init(sample)
    (;st,cfg)=sample
    pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
    cells=[inputs(st,cfg,pt,k,0.) for k in 1:st.nz]
    initial=map(enumerate(cells)) do (k,x)
        (;d,T,rho)=x
        _,_,_,nn=_chem_comp_from_nuc(Float64,rho,cfg,view(st.Y_nuc,:,k))
        z=TR.inventory(d,(nHm=0.,nH2p=0.))
        totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,nn)/rho
        (;rho,T,energy=0.,pressure=0.,z,totals)
    end
    cols=Flow.columns(initial,diff(st.r))
    for (k,s) in enumerate(initial)
        x=cells[k]
        gas=Cell.thermo(x,cols[k][1:3],x.d,TR.ion_pair(s.z),s.totals[4]*s.rho;neutral_reference=true)
        initial[k]=merge(s,gas)
    end
    cells,initial
end

function record_flow(dir,n,i,N,state,masses,f)
    for (k,s) in enumerate(state)
        (;rho,T,energy,pressure,z)=s
        Experiment.append_row(joinpath(dir,"states.csv"),
            (;step=n,i,N,k,mass=masses[k],out=f[k+1],rho,T,energy,pressure,
              NamedTuple{TR.SPECIES}(Tuple(z))...))
    end
end

function flow_replay(root,out,N,last;reuse=true,fixed=false,restart=nothing)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && N>0 && 293<=last<=303
    mkdir(out)
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    initial=native_trial(root,292,contract)
    cells,state=flow_init(initial)
    prior=getproperty.(state,:energy)
    before=initial.st
    boundary=state[end]
    masses=diff(before.m)
    start=292
    if isnothing(restart)
        record_flow(out,start,0,N,state,masses,zeros(length(masses)+1))
    else
        fixed && error("Restart requires the pressure-work mode")
        (;start,state,masses)=restart
        @assert 292<start<last
        before=native_trial(root,start,contract).st
    end
    for n in start+1:last
        sample=native_trial(root,n,contract)
        after=sample.st
        if fixed
            _,reference=flow_init(sample)
            endpoint=getproperty.(reference,:energy)
            for (k,r) in enumerate(reference)
                Experiment.append_row(joinpath(out,"reference.csv"),(;step=n,k,r.energy,r.pressure))
            end
        end
        @assert after.r==before.r
        f=(before.m-after.m)/N
        f[1]=0. # no mass crosses r=0
        for i in 1:N
            fields=[(1-i/N)*before.E[:,k]+(i/N)*after.E[:,k] for k in 1:after.nz]
            prescribed_energy=fixed ? (1-i/N).*prior.+(i/N).*endpoint : nothing
            a=Flow.step(cells,state,masses,f,fields,boundary,after.dt/N;reuse,prescribed_energy)
            state=a.new
            masses=masses.-diff(f)
            record_flow(out,n,i,N,state,masses,f)
            row=(;step=n,i,N,dt=after.dt/N,a.pass,a.solves,a.iterations,a.retries,a.neighbours,a.error,
                  defect=maximum(a.defect),central_T=state[1].T)
            Experiment.append_row(joinpath(out,"work.csv"),row)
            println(row)
            flush(stdout)
        end
        before=after
        fixed && (prior=endpoint)
    end
    (;state,masses,start=last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
  for label in ARGS[3:end]
    fixed=startswith(label,"fixed")
    N=label=="control" ? 1 : parse(Int,fixed ? label[6:end] : label)
    flow_replay(ARGS[1],joinpath(ARGS[2],label),N,303;reuse=label!="control",fixed)
  end
end
