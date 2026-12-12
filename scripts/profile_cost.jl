# julia --project=. scripts/profile_cost.jl [fixture | managed_directory] [--stacks]
# One frozen state, with a warm response cache as in preconditioner reuse.
# Step cost including retries and cold caches is measured in the managed driver.
using Printf, Profile, Random
using Titan, Titan.Residuals, Titan.NewtonKrylov
include("experiment.jl")

function profile_input(source)
    isnothing(source) && return Titan.ABN02.production(:abn02)
    isdir(source) && return Experiment.restore(source)
    if isfile(source)
        # A bare HDF5 file does not identify the halo or boundary conditions.
        # Recognize pinned fixtures and the durable state of a managed run.
        digest = Experiment.digest(source)
        for (label,entry) in Experiment.TOML.parsefile(joinpath(Experiment.LIBRARY,"library.toml"))
            entry["sha256"] == digest && return Experiment.reference(label,-1.0)
        end
        dir = dirname(dirname(abspath(source)))
        record = joinpath(dir,"latest.toml")
        if isfile(record) && Experiment.TOML.parsefile(record)["sha256"] == digest
            return Experiment.restore(dir)
        end
        error("Unidentified checkpoint. Supply a managed run directory or a verified ABN02 fixture.")
    end
    Experiment.reference(source,-1.0)
end

function measure(label,f,repeats)
    f() # compile once before timing
    samples = [@timed f() for _ in 1:repeats]
    best = argmin(s->s.time,samples)
    @printf("%-22s %10.3f ms  %12d bytes\n",label,1e3*best.time,best.bytes)
    flush(stdout)
end

function stacks(label,f,n)
    Profile.clear()
    @profile for _ in 1:n
        f()
    end
    println("Inclusive samples for ",label)
    Profile.print(;format=:flat,sortedby=:count,mincount=2,C=false)
end

function profile_cost(prob; sample=false)
    st,cfg,bc = prob
    L = Experiment.check_layout(st,cfg)
    nk = NKWorkspace(L.neqn, st.nz+1; max_gmres=cfg.solver.gmres_max_iter)
    # Profile the first implicit stage at the saved proposed timestep.
    tr = cfg.solver.integrator == :trbdf2 && st.ctrl.be_fallback_left == 0
    dt = tr ? Trbdf2.GAMMA * st.dt_next : st.dt_next
    θ = tr ? 0.5 : cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
    println((;step=st.step,time_s=st.time,st.nz,mesh=cfg.mesh.mode,dt,θ,threads=Threads.nthreads()))
    old = build_old_stage(st,cfg)
    sc = compute_scales(st,cfg;dt)
    precompute() = Residuals.precomp_nuc_eos(st,old,cfg,θ)
    pre = precompute()
    rng = Xoshiro(0)
    v,w = randn(rng,nk.n) .* 1e-3,randn(rng,nk.n)
    R,δ,Jv,x = ntuple(_->zeros(nk.n),4)
    residual() = residual!(R,δ,st,old,sc,cfg,bc,L,dt,θ;eos_nuc_pre=pre)
    product() = jv_ad!(Jv,v,st,old,sc,cfg,bc,L,dt,θ;eos_nuc_pre=pre,nk)
    assemble() = assemble_band!(nk,st,old,sc,cfg,bc,L,dt,θ;
                                eos_nuc_pre=pre,precond_only=cfg.solver.use_krylov)
    measure("residual",residual,5)
    measure("Jacobian product",product,5)
    measure("precompute",precompute,3)
    measure("band assembly",assemble,2)
    factor() = BlockSolver.factorize!(nk.penta,nk.E) || error("Singular band matrix")
    measure("factorization",factor,3)
    measure("band solve",()->BlockSolver.solve!(x,nk.penta,w),5)
    all(a->all(isfinite,a),(R,Jv,x)) || error("Nonfinite profile result")
    println((;workspace_bytes=Base.summarysize(nk),process_peak_rss_bytes=Int(Sys.maxrss())))
    if sample
        stacks("residual",residual,60)
        stacks("Jacobian product",product,40)
        stacks("band assembly",assemble,2)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    sources = filter(!=("--stacks"),ARGS)
    length(sources) <= 1 || error("Expected one fixture or managed directory")
    profile_cost(profile_input(isempty(sources) ? nothing : only(sources));sample="--stacks" in ARGS)
end
