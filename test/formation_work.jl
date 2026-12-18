# Record the individual mechanical terms before the gas energy row is
# combined with the radiation rows. Never load this in a running solver.
include("../scripts/cloud_velocity.jl")
include("../scripts/replay_tables.jl")
include("observe_energy.jl")
using Titan.Gravity: add_gravity_work!
using LinearAlgebra: BLAS

function mechanical(tables,root,out,start,stop,n)
    pin = joinpath(root,"pin","prefix.sha256")
    replay_tables(tables,root)
    trial_replay(root,pin,out,start:stop,n;ir_snapshot=true) do st,cfg,bc,L,sink
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        @assert cfg.hydro.compatible_gravity_work && cfg.hydro.gravity===:newtonian
        @assert cfg.mesh.geometry===:spherical && !cfg.hydro.hydrostatic
        @assert w.rθ==st.r && w.dθ==st.rho && w.uθ==st.u && w.mθ==st.m
        # Evaluate the correction in an empty row for a cancellation-free
        # measurement, then check its original accumulation order separately.
        idx = L.it:L.neqn:st.nz*L.neqn
        zeroed = zeros(length(sink[:residual]))
        prior = copy(zeroed)
        prior[idx] .= sink[:prior]
        for row in (zeroed,prior)
            add_gravity_work!(row,L,st.r,st.m,st.u,w.dmθ,w.dmdt,bc.ext_halo)
        end
        @assert prior[idx]==sink[:post]
        for k in 1:n
            a = sink[:central][k]
            @assert iszero(a.kinetic) && iszero(a.history)
            row = (;step=st.step,shell=k,gravity=-zeroed[idx[k]],
                   a.kin_adv,a.visc,a.pressure)
            all(isfinite,values(row)) || error("Invalid energy row")
            Experiment.append_row(joinpath(out,"powers.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,start:stop)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
length(ARGS)==6 || error("Expected TABLES SLICE FRESH_DIR FIRST LAST COUNT")
observe_energy()
Base.invokelatest(mechanical,ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
