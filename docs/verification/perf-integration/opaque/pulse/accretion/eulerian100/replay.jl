# Run against upstream 82ab0736 with one Julia thread.
using Titan, Titan.Config, Titan.IO, Titan.Residuals, Titan.Trbdf2
using Titan.NewtonKrylov, Titan.EnergyLedger, Titan.Constants
using SHA, TOML, LinearAlgebra
include(joinpath(pkgdir(Titan), "scripts", "h2_inputs.jl"))
include(joinpath(pkgdir(Titan), "scripts", "cia_inputs.jl"))

function branch(st0, cfg, bc, tables, out, n)
    tag = "n$(n)-$(cfg.hydro.compatible_gravity_work)"
    st = copy(st0)
    lines = H2Coupling(tables, st.nz)
    Titan.Trbdf2.check_h2_mode(st,cfg,lines)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    dt = 16384.0 / n
    for i in 1:n
        prev, stage = copy(st), copy(st)
        run = @timed advance_step!(st,nk,cfg,bc,L;dt_cap=dt,lines,st_g_out=stage)
        res = run.value
        @assert res.ok && res.mode == :trbdf2 && res.dt_used == dt
        ledger = check_trbdf2_energy(prev,stage,st,cfg,bc,dt;h2=res.h2)
        peak = argmin(st.u)
        row = (tag,i,dt,res.niters,res.err_est,run.time,run.bytes,st.T[1],st.rho[1],
               st.u[peak],st.m[peak]/M_SUN,ledger.dE_tot,ledger.flux_work,
               ledger.src_net,ledger.imbalance,ledger.rel_imbalance,res.h2.escaped_erg)
        println(join(row, ",")); flush(stdout)
        open(joinpath(out,"steps.csv"),"a") do io
            println(io,join(row,","))
        end
    end
    file = joinpath(out,"$tag.h5")
    save_checkpoint(file,st,cfg)
    saved, saved_cfg = load_checkpoint(file)
    @assert isequal(saved,st) && saved_cfg == cfg
    st
end

function replay(input, lit, out)
    @assert Threads.nthreads()==1
    BLAS.set_num_threads(1)
    @assert bytes2hex(open(sha256,input)) == "b8de71365579260b1e99e2d5b769eadf6e0a71a3ad548503c2c346b9031d2497"
    mkdir(out)
    st, orig = load_checkpoint(input)
    @assert st.step==375 && st.nz==100 && orig.hydro.gravity==:tov_1pn
    tables = H2Inputs.load(lit)
    CIAInputs.prepare(lit,orig,tables)
    prob = Titan.ABN02.production(:eulerian;nz=100,inner_rsun=3e-4,spacing=:sinh,
        transient_ir=true,matched_ir=true,reconstruct_ir=true,h2_tables=tables,
        h2_spectrum=:racppk,include_convection=true)
    @assert prob.st.r == st.r
    d = Titan.Config.config_to_dict(orig)
    d["solver"]["nchunks"] = 1
    d["hydro"]["gravity"] = "newtonian"
    @assert !d["hydro"]["compatible_gravity_work"]
    write(joinpath(out,"steps.csv"),"trial,i,dt_s,newton,error,wall_s,bytes,Tc,rhoc,u_peak,M_peak,dE,flux,src,imbalance,rel_imbalance,h2_escape\n")
    for n in (1,2,4)
        for flag in (false,true)
            d["hydro"]["compatible_gravity_work"] = flag
            cfg = Titan.Config.config_from_dict(d)
            validate_config(cfg)
            println("Starting n=$n corrected=$flag"); flush(stdout)
            last = branch(st,cfg,prob.bc,tables,out,n)
            @assert last.time == st.time + 16384 && last.time_lo == st.time_lo
        end
    end
end
replay(ARGS...)
