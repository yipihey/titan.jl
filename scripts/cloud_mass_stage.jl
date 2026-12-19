# Observe the retry solver in a fresh process. Require exact reproduction
# of the archived one-bin endpoint before using the iteration history.
include("experiment.jl")
include("replay_tables.jl")
using Titan
using Titan.Trbdf2: advance_step!, H2Coupling
using Titan.NewtonKrylov: NKWorkspace
using Titan.EnergyLedger: check_trbdf2_energy

function record(path, L, nk, st, old, dt, theta, it, kind, alpha, dmax, scales, weights, before, after)
    rows = L.id:L.neqn:st.nz*L.neqn
    scaled(r,j) = abs(r[j])*weights[j]/(scales[j]>0 ? scales[j] : 1)
    function balance(r)
        vals = r[rows] .* dt
        worst = argmax(abs.(vals))
        j = argmax([scaled(r,i) for i in eachindex(r)])
        (;total=sum(vals),gross=sum(abs,vals),worst,raw=vals[worst],
          mass_norm=maximum(i->scaled(r,i),rows),peak=scaled(r,j),
          block=cld(j,L.neqn),eq=mod1(j,L.neqn))
    end
    init = balance(before)
    last = balance(after)
    row = (;dt,theta,it,kind,alpha,dmax,initial_g=init.total,initial_gross_g=init.gross,
           final_g=last.total,final_gross_g=last.gross,peak_zone=last.worst,worst_g=last.raw,
           mass_norm=last.mass_norm,peak=last.peak,block=last.block,eq=last.eq,
           d83=st.rho[83]/old.rho[83]-1,d84=st.rho[84]/old.rho[84]-1,
           T83=st.T[83],T84=st.T[84])
    Experiment.append_row(path,row)
end

function observe(out)
    src = joinpath(pkgdir(Titan),"src","solver","NewtonKrylov.jl")
    Experiment.digest(src) == "e6f08fed1314088b81cd77d76a0c6a5f54fa8c64356118ea1ee88f8b224a781e" ||
        error("Expected the bd27ffdb solver")
    code = read(src,String)
    body = code[first(findfirst("function newton_solve!",code)):prevind(code,first(findfirst("include(\"JacobianChecks.jl\")",code)))]
    line = "if !accepted\n            # With no accepted iterate"
    inspect = """
        let kind = !accepted ? :rejected : did_cauchy ? :cauchy : did_crease ? :crease : :newton
            Main.record($(repr(joinpath(out,"steps.csv"))),L,nk,st,old,dt,θ,it,kind,
                accepted ? α_acc : 0., accepted ? dmax_acc : dmax, row_mer,w_row,
                nk.R0,accepted ? nk.R_try : nk.R0)
        end
        """
    for (key, text) in ((line, inspect),
            ("return (converged = true, niters = it, dmax = min(",
             "Main.Experiment.append_row($(repr(joinpath(out,"exits.csv"))), (;dt,theta=θ,it,exit=:no_descent,actual=trueres,cap=max(0.5*tol,1e-10)))\n"),
            ("return (converged = true, niters = it, dmax = (qs_conv",
             "Main.Experiment.append_row($(repr(joinpath(out,"exits.csv"))), (;dt,theta=θ,it,exit=(step_conv ? :step : qs_conv ? :qs : :rescue),actual=tr_f,cap=tr_cap))\n"))
        count(key,body)==1 || error("Unexpected solver control flow")
        body = replace(body,key=>text*key)
    end
    Base.include_string(Titan.NewtonKrylov,body,src)
end

function trial(tables, root, target, out)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    path = joinpath(root,"ck/ck_000000136.h5")
    hashes = Experiment.digest.((path,target))
    initial,a = load_checkpoint(path)
    expected,b = load_checkpoint(target)
    @assert cfg==a==b && expected.step==137 && initial.step==136
    st,stage = copy(initial),copy(initial)
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(tables,st.nz)
    cap = expected.time-initial.time
    @assert cap == expected.dt
    res = advance_step!(st,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
    @assert res.ok && res.mode==:trbdf2 && isequal(st,expected)
    x = check_trbdf2_energy(initial,stage,st,cfg,bc,res.dt_used;h2=res.h2)
    @assert hashes == Experiment.digest.((path,target))
    Experiment.append_row(joinpath(out,"matched.csv"),
        (;start_sha256=hashes[1],end_sha256=hashes[2],cap,res.err_est,x.imbalance))
    println((;res.niters,x.imbalance,matched=true))
end

if abspath(PROGRAM_FILE)==@__FILE__
    tables,run,target,out = ARGS
    mkdir(out)
    observe(abspath(out))
    Base.invokelatest(trial,replay_tables(tables,run),run,target,out)
end
