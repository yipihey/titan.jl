# Evaluate gas and H₂ rows from the same accepted implicit stages.
# Keep the two existing replay drivers' entry points in separate namespaces.
include("central_energy.jl")
module Molecules
include("front_h2.jl")
end

# Evaluate both orders of the finite temperature change at fixed
# composition, density and radiation. Neither scratch state is advanced.
function exchanged_energy(base,temperature,cfg)
    trial=copy(base)
    @assert trial.T !== base.T
    copyto!(trial.T,temperature)
    build_old_stage(trial,cfg).e_int
end

function upstream(lit,root,window,out,start,stop,shells)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert start<stop && !isempty(shells)
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,start:stop)
    @assert cfg.mesh.mode==:eulerian && cfg.hydro.compatible_gravity_work
    @assert 3<=first(shells)<=last(shells)<=target.nz-2
    @assert cfg.convection.enabled && cfg.microphysics.include_h2_ali
    replay_tables(lit,cfg)
    initial=archived_cloud_state(root,cfg,start)
    mkdir(out)
    # Use the internal energy at the beginning of *each* step as its
    # fixed reference on both legs. The BDF old state is extrapolated.
    reference=Ref(build_old_stage(initial,cfg))
    previous=Ref(initial)
    function observe(io,flux,mode,n,i,j,st,old,cfg,bc,L,h,theta,weight,_,lines,step)
        if j==1
            reference[]=old
        else
            @assert isequal(st,archived_cloud_state(root,cfg,step))
            before=previous[]
            @assert before.step==step-1
            old_at_T1=exchanged_energy(before,st.T,cfg)
            new_at_T0=exchanged_energy(st,before.T,cfg)
            current=build_old_stage(st,cfg)
            for k in shells
                Experiment.append_row(joinpath(out,"eos.csv"),
                    (;step,k,T0=before.T[k],T1=st.T[k],e00=reference[].e_int[k],
                      e10=old_at_T1[k],e01=new_at_T0[k],e11=current.e_int[k]))
            end
            previous[]=st
        end
        function chemistry(n,i,j,s,L,sink)
            w=_resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
            # Include both upwind stencils so that the reconstruction can
            # be checked independently even if a face changes direction.
            for k in first(shells)-2:last(shells)+2
                Experiment.append_row(joinpath(out,"stencil.csv"),
                    (;step,j,k,e=w.eθ[k],x=w.xθ[Molecules.I_H2,k]))
            end
            for k in shells
                r=Molecules.h2_stage_row(s,old,L,h,theta,k,sink)
                pair=Molecules.neutral_pair(cfg,w,k,sink)
                rates=sink[:h2_sources][k]
                Experiment.append_row(joinpath(out,"species.csv"),
                    (;n,i,r...,eval_mass=w.dmθ[k],rates...,pair...,
                      face_in=w.dmdt[k],face_out=w.dmdt[k+1],T_end=s.T[k]))
            end
        end
        snapshot(io,flux,mode,n,i,j,st,old,cfg,bc,L,h,theta,weight,reference[],lines,step;
                 shells,record=chemistry,bands=joinpath(out,"groups.csv"))
    end
    open(joinpath(out,"gas.csv"),"w") do io
        final=series(io,window,"cloud",1,initial,cfg,bc;dir=joinpath(window,"bins-1"),
                     flux=joinpath(out,"boundary.csv"),observe,
                     stage_prefix="tr-only-",end_prefix="step-")
        @assert isequal(final,target)
    end
    verify_cloud_inputs(root,pin,start:stop)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    observe_energy()
    Base.invokelatest(upstream,ARGS[1:4]...,parse.(Int,ARGS[5:6])...,parse(Int,ARGS[7]):parse(Int,ARGS[8]))
end
