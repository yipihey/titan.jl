# Rebuild the local change plus flow divergence from the saved snapshots,
# independently of the stage history routine and its internal solver state.
include("ion_thermal.jl")
using StaticArrays: SVector

function read_profile(io,header)
    map(1:100) do k
        r=NamedTuple{header}(Tuple(parse.(Float64,split(readline(io),','))))
        @assert r.k==k
        z=SVector(ntuple(i->getproperty(r,TR.SPECIES[i]),12))
        (;r.mass,r.rho,r.T,r.energy,r.pressure,r.out,z)
    end
end

function audit_step(inputs,old,new,outer,dt,fields)
    # For each species, the left-hand side is
    # (M' y' - M y + F_r y_r - F_l y_l)/(V dt).
    # Reconstruct an equivalent prior for the independent flux sums.
    cols=(0.,0.,0.)
    column=0.
    peak=zeros(5)
    for j in reverse(eachindex(new))
        a,b=old[j],new[j]
        l=j==1 ? 0. : new[j-1].out
        r=b.out
        prior=a.z*(a.mass/a.rho)
        if l>0
            left=new[j-1]
            prior+=left.z*(l/left.rho)
        end
        if r<0
            right=j==length(new) ? outer : new[j+1]
            prior-=right.z*(r/right.rho)
        end
        weight=a.mass+max(l,0.)+max(-r,0.)
        z0=prior*(b.rho/weight)
        width=inputs[j].interval[3]
        d=inputs[j].d
        # No temperature or ion abundance is inferred from a previous
        # solve. Evaluate the existing network at the actual output.
        z=b.z
        total=(nH_tot=z[1]+z[4]+2z[3]+z[11]+2z[12]+z[7],
               nD_tot=z[5]+z[6]+z[7],nHe_tot=z[8]+z[9]+z[10])
        base=TR.material(merge(d,total),z0)
        trial=Cell.at_temperature(merge(inputs[j],(;d=base,E=fields[j],rho=b.rho,
            interval=(dt*b.mass/weight,column,width))),b.T)
        p=TR.ion_pair(z0)
        u=Cell.residual(trial,cols,p,SVector{10}(z[1:10]);both_endpoints=true)
        # The balance must refer to the actual ions carried on disk.
        # Replace only the two eliminated densities in the diagnostic.
        result=merge(u,(ions=merge(u.ions,TR.ion_pair(z)),))
        check=flux_error(trial,p,result)
        peak=max.(peak,(check.minus,check.plus,check.h2,check.hp,check.electron))
        cols=cols .+ width .* (z[1],z[8],z[9])
        column+=width*z[3]
    end
    peak
end

function audit_flow(root,folder,out,levels)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    samples=[native_trial(root,n,contract) for n in 292:303]
    (;st,cfg)=first(samples)
    pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
    cells=[inputs(st,cfg,pt,k,0.) for k in 1:st.nz]
    for N in levels
        open(joinpath(folder,string(N),"states.csv")) do io
            header=Tuple(Symbol.(split(readline(io),',')))
            old=read_profile(io,header)
            outer=old[end]
            for n in 293:303
                a,b=samples[n-292].st,samples[n-291].st
                worst=zeros(5)
                for i in 1:N
                    next=read_profile(io,header)
                    field=[(1-i/N)*a.E[:,k]+(i/N)*b.E[:,k] for k in 1:st.nz]
                    defects=audit_step(cells,old,next,outer,b.dt/N,field)
                    worst=max.(worst,defects)
                    old=next
                end
                Experiment.append_row(out,(;N,step=n,minus=worst[1],plus=worst[2],
                    h2=worst[3],hp=worst[4],electron=worst[5]))
            end
            @assert eof(io)
        end
    end
end

audit_flow(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
