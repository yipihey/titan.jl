# Reconstruct the endpoint angular coefficients on a pinned interval.
# These snapshots do not supply the earlier implicit stage coefficients.
include("../scripts/cloud_surface.jl")
using Titan.Residuals: _face_tie, _thin_flux_over_c
using LinearAlgebra: BLAS

function optical_donor(lit,root,out,first,last,inner,outer)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    replay_tables(lit,cfg)
    @assert 0<inner<outer
    trial_replay(root,pin,out,first:last,outer;ir_snapshot=true) do s,model,bc,L,sink
        @assert cfg==model && L.ng==6 && bc.rad_outer==:cmb
        w=_resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        @assert w.rθ==s.r && w.Eθ==s.E
        for k in inner:outer
            j=k+1
            h=sink[:h_edd][2,j]
            tie=_face_tie(w,2,j,cfg.radiation)
            target=C_LIGHT*_thin_flux_over_c(h,s.E[2,k],s.E[2,k+1])
            Experiment.append_row(joinpath(out,"faces.csv"),
                (;step=s.step,k,r=s.r[j],h,tie,target,stored=s.F[2,j],E=s.E[2,k]))
        end
    end
    verify_cloud_inputs(root,pin,first:last)
end

optical_donor(ARGS[1:3]...,parse.(Int,ARGS[4:7])...)
