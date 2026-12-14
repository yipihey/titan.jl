# Measure major data structures without running the time integrator.
# Use one layout and the actual line tables for every size. Hypothetical
# zone counts allocate arrays only and do not define new initial states.
using Titan, LinearAlgebra
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function workspace_sizes(L,cfg,tables,nz)
    NK = Titan.NewtonKrylov
    R = Titan.Residuals
    nk = NK.NKWorkspace(L.neqn,nz+1;max_gmres=cfg.solver.gmres_max_iter)
    # Match the 25-lane Schur preconditioner in Run 60 BandAssembly.jl.
    cfg.solver.use_krylov && cfg.solver.precond_schur_nuc &&
        cfg.microphysics.kinetics==:primordial_coupled &&
        0<L.ny<=NK._BAND_FAST_CHUNK && L.neqn-L.ny<NK._BAND_FAST_CHUNK ||
        error("Expected the reduced nuclear band assembly")
    resize!(nk.δd_band25,nk.n)
    resize!(nk.Rd_band25,nk.n)
    resize!(nk.Fd_band25,nk.nb)
    residual(T) = R._ResidWS(T,nz,L.ng,L.ns,L.ny)
    buffers = (residual(Float64),residual(NK._NKJvDual),residual(NK._NKBandFastDual))
    lines = Titan.Trbdf2.H2Coupling(tables,nz)
    # These subsets describe where the memory goes and overlap the
    # component totals. Count every reachable allocation once in total.
    (;zones=nz,newton_bytes=Base.summarysize(nk),band_bytes=Base.summarysize(nk.E),
      factor_bytes=Base.summarysize(nk.penta),basis_bytes=Base.summarysize((nk.V,nk.Z)),
      residual_bytes=Base.summarysize(buffers),line_bytes=Base.summarysize(lines),
      table_bytes=Base.summarysize(tables),total_bytes=Base.summarysize((nk,buffers,lines)))
end

function measure_storage(lit,root,pin,out,step)
    Threads.nthreads()==BLAS.get_num_threads()==1 || error("Use one thread")
    verify_cloud_inputs(root,pin,[step])
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    s = archived_cloud_state(root,cfg,step)
    L = Experiment.check_layout(s,cfg)
    s.nnuc==L.ny || error("Unmatched nuclear layout")
    tables = replay_tables(lit,cfg)
    mkdir(out)
    Experiment.append_row(joinpath(out,"state.csv"),
        (;step,zones=s.nz,equations=L.neqn,groups=L.ng,levels=s.nh2lev,
          gmres=cfg.solver.gmres_max_iter,state_bytes=Base.summarysize(s)))
    for nz in (s.nz,2*s.nz,4*s.nz)
        row = workspace_sizes(L,cfg,tables,nz)
        # Check the sizes of the known dense arrays independently.
        n = L.neqn*(nz+1)
        row.band_bytes >= 5*n*L.neqn*sizeof(Float64) || error("Missing matrix storage")
        row.basis_bytes >= n*(2*cfg.solver.gmres_max_iter+1)*sizeof(Float64) ||
            error("Missing Arnoldi storage")
        row.newton_bytes >= row.band_bytes+row.factor_bytes+row.basis_bytes ||
            error("Overlapping Newton arrays")
        Experiment.append_row(joinpath(out,"workspace.csv"),row)
        println(row)
    end
    verify_cloud_inputs(root,pin,[step])
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected TABLES RUN PIN OUTPUT STEP")
    measure_storage(ARGS[1:4]...,parse(Int,ARGS[5]))
end
