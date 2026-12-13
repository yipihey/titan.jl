# Replay a stationary accepted cloud step from disk with progressively
# smaller hard caps. The run is read-only and each probe has fresh caches.
include("experiment.jl")
include("replay_tables.jl")
using Titan, Test
using Titan.Trbdf2: advance_step!, H2Coupling
using Titan.NewtonKrylov: NKWorkspace
using Titan.EnergyLedger: check_step_energy, check_trbdf2_energy
using Printf: @sprintf

function probes(tables,root,out,step,divisors)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    hashes = Experiment.digest.(paths)
    initial,a = load_checkpoint(paths[1])
    stalled,b = load_checkpoint(paths[2])
    fields = (:r,:m,:u,:rho,:T,:E,:F,:w,:x_chem,:Y_nuc,:h2_pops)
    same(x,y) = all(k -> getfield(x,k) == getfield(y,k), fields)
    a == cfg == b && initial.step == step-1 && stalled.step == step &&
        initial.time < stalled.time && same(initial,stalled) || error("Expected a stationary archive pair")
    L = Experiment.check_layout(initial,cfg)
    mkdir(out)
    for n in divisors
        n >= 1 || error("Expected a positive divisor")
        st,stage = copy(initial),copy(initial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        cap = stalled.dt/n
        res = advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
        res.ok || error("No accepted step at divisor $n, mode $(res.mode)")
        h2 = res.h2
        ledger = res.mode == :trbdf2 ? check_trbdf2_energy(initial,stage,st,cfg,bc,res.dt_used;h2) :
            check_step_energy(initial,st,cfg,bc,res.dt_used,1.0;h2)
        row = (;step,divisor=n,cap,dt=res.dt_used,st.time,res.mode,res.err_est,res.niters,
               gmres=nk.gmres_total,retries=st.ctrl.n_reject_newton-initial.ctrl.n_reject_newton,
               changed=!same(initial,st),dT83=st.T[83]-initial.T[83],dT84=st.T[84]-initial.T[84],
               ledger.dE_tot,ledger.flux_work,ledger.src_net,ledger.imbalance,h2.escaped_erg)
        Experiment.append_row(joinpath(out,"attempts.csv"),row)
        println(row)
        flush(stdout)
        save_checkpoint(joinpath(out,"cap-$n.h5"),st,cfg)
        @test 0 < res.dt_used <= cap
        @test st.step == step && st.time == initial.time + res.dt_used
        @test row.changed
        @test isfinite(ledger.imbalance)
    end
    @test hashes == Experiment.digest.(paths)
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)>=5 || error("Expected TABLES RUN NEW_OUT STEP DIVISORS...")
    probes(replay_tables(ARGS[1],ARGS[2]),ARGS[2],ARGS[3],parse(Int,ARGS[4]),parse.(Int,ARGS[5:end]))
end
