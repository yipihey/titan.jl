# Replay the unchanged historical ABN02 fixtures. No reset of the stored
# controller or the innermost radius. Save rejected attempts in the counters.
using Titan, LinearAlgebra
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: advance_step!
using Titan.EnergyLedger: check_trbdf2_energy
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("isotope_arithmetic.jl")
include("../scripts/cloud_refinement.jl")
include("burning_fixture.jl")
include("balanced_faces.jl")

function replay(label,out,parts,compatible,joint;first_interval=false)
    (;st,cfg,bc) = fixture(label,compatible;joint)
    @assert cfg.hydro.gravity===:newtonian && cfg.microphysics.include_nucnet
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.kinetics===:primordial_coupled
    # These legacy fixtures have a stale transfer flag but no line state.
    @assert st.nh2lev==0 && isempty(cfg.microphysics.h2_tables_sha256) && cfg.mesh.mode===:eulerian
    @assert !cfg.hydro.compensated_density && !cfg.radiation.compensated_exchange
    L = Experiment.check_layout(st,cfg)
    @show label st.step st.dt_next st.T[1] st.r[1]
    flush(stdout)
    for n in parts
        dir = mkdir(joinpath(out,string(n)))
        s = copy(st)
        nk = NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        i = 0
        for goal in 1:(first_interval ? n÷32 : n)
            target = Titan.State.clock_after(_clock(st)...,st.dt_next*(goal/n))
            while _clock(s)<target
                i += 1
                old,mid = copy(s),copy(s)
                gm = nk.gmres_total
                dt_cap = refinement_cap(_clock(s),target,s.dt_next,cfg.solver.dt_min,true;balanced=true)
                timing = @timed advance_step!(s,nk,cfg,bc,L;dt_cap,st_g_out=mid)
                r = timing.value
                row = (;n,i,goal,dt_cap,r.dt_used,r.ok,r.mode,r.niters,r.err_est,gmres=nk.gmres_total-gm,
                       retry=s.ctrl.n_reject_newton-old.ctrl.n_reject_newton,
                       error_retry=s.ctrl.n_reject_err-old.ctrl.n_reject_err)
                println(row)
                flush(stdout)
                Experiment.append_row(joinpath(out,"steps.csv"),row)
                Experiment.append_row(joinpath(out,"cost.csv"),(;n,i,wall_s=timing.time,compile_s=timing.compile_time,
                    bytes=timing.bytes,peak_rss_bytes=Sys.maxrss()))
                r.ok || error("Failed step $i")
                save_checkpoint(joinpath(dir,"end-$i.h5"),s,cfg)
                r.mode==:trbdf2 || error("Unexpected $(r.mode)")
                save_checkpoint(joinpath(dir,"tr-$i.h5"),mid,cfg)
                b = check_trbdf2_energy(old,mid,s,cfg,bc,r.dt_used)
                energy = (;n,i,b.dE_tot,b.flux_work,b.src_net,b.imbalance,T=s.T[1],rho=s.rho[1],
                          dYp=s.Y_nuc[1,1]-old.Y_nuc[1,1],dYd=s.Y_nuc[2,1]-old.Y_nuc[2,1])
                println(energy)
                flush(stdout)
                Experiment.append_row(joinpath(out,"energy.csv"),energy)
                @assert _clock(old)<_clock(s)<=target
            end
            @assert _clock(s)==target
        end
    end
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1 && length(ARGS)>=4
mode,label,out = ARGS[1:3]
parts = parse.(Int,ARGS[4:end])
@assert all(ispow2,parts) && allunique(parts)
if mode in ("first","temperature","finer_start","finest_start")
    # Each partition must land on the first target of the 32-step run.
    @assert label=="deuterium" && basename(out)==mode && minimum(parts)>=32
    if mode=="temperature"
        # Only the temperature curvature enters at full weight. All
        # other terms and the rejection and retry rules stay intact.
        change_method(Titan.Trbdf2,"src/solver/ErrorControl.jl",
            ("bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b",),
            "function estimate_error(",["e_T   = wc * fac *"=>"e_T   = fac *"])
    end
    mkdir(out)
    Base.invokelatest(replay,label,out,parts,true,true;first_interval=true)
    exit()
end
joint = mode in TYPED_BURNING_TRIALS
@assert joint || mode in ("native","paired","restored","gravity","combined","bounded","allfaces","balanced","guard")
mkdir(out)
burning_arithmetic(mode)
mode in ("bounded","allfaces") && install_graded(mode=="allfaces")
mode in ("balanced","guard") && install_balanced()
mode=="guard" && isotope_projection()
compatible = joint || mode in ("gravity","combined","bounded","allfaces","balanced","guard")
Base.invokelatest(replay,label,out,parts,compatible,joint)
