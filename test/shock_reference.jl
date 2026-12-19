# Re-evaluate storage at a constant energy offset on saved Run 104
# checkpoints. No additional rates or changed Newton updates.
include("neutral_increment.jl")
include("../scripts/verified_cloud.jl")

function reference_profile(st,cfg,offset)
    cols=state_lyman_cols(st,cfg)
    map(1:st.nz) do k
        v=energies(st,cfg,k,cols)
        m=(BigFloat(st.rho[k])+st.rho_lo[k])*zone_volume(st.r[k],st.r[k+1],true)
        (;m,e=v.e,f=v.f,err=m*(BigFloat(v.f)+offset-v.e))
    end
end

function probe_storage(lit,root,window,out,counts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,_=verified_replay_context(root,pin,1947:1948)
    replay_tables(lit,cfg)
    start=archived_cloud_state(root,cfg,1947)
    offset=BigFloat(E0_H)*cfg.microphysics.x_primordial/M_H
    original=reference_profile(start,cfg,offset)
    for bins in counts
        a=start
        A=original
        for seq in 1:bins
            path=joinpath(window,"bins-$bins","step-$(1947+seq).h5")
            b,cfg_b=load_checkpoint(path)
            @assert cfg_b==cfg && b.r==a.r && b.step==a.step+1
            @assert (b.time,b.time_lo)==Titan.State.clock_after(a.time,a.time_lo,b.dt)
            B=reference_profile(b,cfg,offset)
            forward=gas_direction(a,b,cfg)
            backward=-gas_direction(b,a,cfg)
            thermal=gas_direction(a,b,cfg;temperature_only=true)
            for k in 1:b.nz
                x,y=A[k],B[k]
                change=y.m*y.e-x.m*x.e
                fixed=y.m*y.f-x.m*x.f+offset*(y.m-x.m)
                # Correct for exactly the same offset per gram in the
                # transported mass. Only arithmetic differences remain.
                row=(;bins,seq,k,T=b.T[k],dT=b.T[k]-a.T[k],mass=Float64(y.m),
                     specific=y.e,shifted=y.f,change=Float64(change),fixed=Float64(fixed),
                     gap=Float64(y.err-x.err),spacing=Float64(y.m*eps(y.e)),
                     shifted_spacing=Float64(y.m*eps(y.f)),thermal=thermal[k],
                     forward=forward[k],backward=backward[k])
                @assert all(isfinite,values(row))
                Experiment.append_row(out,row)
            end
            a,A=b,B
        end
        @assert (a.time,a.time_lo)==(target.time,target.time_lo)
        println("Verified energy reference at ",bins," substeps")
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,1947:1948)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    define_reference()
    Base.invokelatest(probe_storage,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
