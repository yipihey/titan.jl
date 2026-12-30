# Compare supported z19 initial clouds before the first H2 population solve.
# julia --project=. scripts/band_initial.jl TABLES PARENT_RUN
using Titan
using Titan.Constants: R_SUN
include("experiment.jl")

function compare_initial(lit,root)
    tables = Experiment.H2Inputs.load(lit)
    opts = (;core_cells=4,refine_log=(35,4),inner_rsun=0.02316917068133499,
            cloud_msun=20000.,support_msun=72.48364088190752,matched_ir=true,
            reconstruct_ir=true,h2_tables=tables,h2_spectrum=:racppk,rtol=0.0003125)
    base = Titan.ABN02.production(:z19;nz=209,opts...)
    a = base.st
    saved,_ = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    @assert a.r == saved.r && a.m == saved.m && a.u == saved.u
    @assert a.rho == saved.rho && a.T == saved.T
    println("nz,parts,inner_Rsun,outer_Rsun,max_rel_m,max_abs_u_cm_s,max_rel_mean_rho,band_mass_g,outer_mass_g")
    for n in (1,2,4)
        nz = a.nz + (n-1)*24
        prob = n==1 ? base : Titan.ABN02.production(:z19; nz,opts...,refine_band=(117,140,n))
        b = prob.st
        keep = [1:116;117:n:117+24*n;118+24*n:nz+1]
        @assert prob.cfg == base.cfg && Experiment.boundary_dict(prob.bc) == Experiment.boundary_dict(base.bc)
        @assert a.r == b.r[keep] && a.m[end] == b.m[end] && a.m[1] == b.m[1] == 0.
        m = b.m[keep]
        # Common shell volumes cancel in the ratio of mean densities.
        dm = maximum(abs.(m[2:end] ./ a.m[2:end] .- 1))
        du = maximum(abs.(a.u .- b.u[keep]))
        drho = maximum(abs.(diff(m) ./ diff(a.m) .- 1))
        println(join((nz,n,a.r[117]/R_SUN,a.r[141]/R_SUN,dm,du,drho,m[141]-m[117],m[end]),","))
    end
end
compare_initial(ARGS...)
