# Equal physical times on either side of the band change. Use this same
# file with two pinned --project paths. All output is scratch data.
include("audit_surface_inputs.jl")
using LinearAlgebra, SHA
using Titan.NewtonKrylov: NKWorkspace
using Titan.Residuals: EqLayout
using Titan.Trbdf2: advance_step!
using Titan.EnergyLedger: check_trbdf2_energy

const intervals = (132953820.54810907,79772292.328865439)

function integrate(root,out)
    mkdir(out)
    bc,snapshot = audit_inputs(root)
    @assert bytes2hex(sha256(read(checkpoint_path(root,3870)))) ==
        "dc042e8a16269691f11fecbce683f09a212c764a6522d12a33a1cfd318ec74a2"
    s,cfg = snapshot(3870)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,s.nz+1; max_gmres=cfg.solver.gmres_max_iter)
    @show pkgdir(Titan) VERSION cfg.solver.dterr_rtol
    for dt in intervals
        start,mid = copy(s),copy(s)
        log = NamedTuple[]
        t = @elapsed result = advance_step!(s,nk,cfg,bc,L;dt_cap=dt,stage_log=log,st_g_out=mid)
        println("Step ",s.step," wall_s=",t," result=",result)
        foreach(println,log)
        flush(stdout)
        @assert result.ok && result.mode == :trbdf2 && result.dt_used == dt
        Titan.save_checkpoint(joinpath(out,"$(s.step).h5"),s,cfg)
        ledger = check_trbdf2_energy(start,mid,s,cfg,bc,dt)
        @show ledger.dE_tot ledger.flux_work ledger.src_net ledger.imbalance ledger.rel_imbalance
        flush(stdout)
    end
end

function compare(a,b)
    println("step,field,component,max_abs,reference_max_abs,max_pointwise_relative")
    for k in 3871:3872
        s,c = Titan.load_checkpoint(joinpath(a,"$k.h5"))
        t,d = Titan.load_checkpoint(joinpath(b,"$k.h5"))
        @assert Titan.Config.config_to_dict(c) == Titan.Config.config_to_dict(d)
        @assert s.step == t.step == k && s.time == t.time && s.time_lo == t.time_lo
        @assert s.dt == t.dt && s.r == t.r
        for f in fieldnames(typeof(s))
            x,y = getfield(s,f),getfield(t,f)
            x isa AbstractArray && !isempty(x) || continue
            @assert size(x) == size(y) && all(isfinite,x) && all(isfinite,y)
            for (i,(u,v)) in enumerate(zip(eachrow(reshape(x,:,size(x,ndims(x)))),
                                          eachrow(reshape(y,:,size(y,ndims(y))))))
                δ = abs.(u .- v)
                # Fractional errors only for strictly positive gas fields.
                rel = f in (:rho,:T) ? maximum(δ ./ u) : ""
                println(join((k,f,i,maximum(δ),maximum(abs,u),rel),","))
            end
        end
    end
end

@assert Threads.nthreads() == BLAS.get_num_threads() == 1
ARGS[1] == "compare" ? compare(ARGS[2:3]...) : integrate(ARGS[1:2]...)
