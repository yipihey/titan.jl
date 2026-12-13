# Evaluate an experimental eddy operator on an unchanged, verified trajectory.
# This deliberately does not require agreement with the original heat flux.
include("experiment.jl")
using Titan
using Titan.Residuals: build_old_stage
using Titan.Trbdf2: _line_snapshot
using Titan.TDC: tdc_mlt_zeta
using Printf: @sprintf

function eddy_replay(root,manifest,out,first,last,n)
    latest,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(latest,cfg)
    1 <= first <= last <= latest.step && 1 <= n < latest.nz && L.ng > 0 &&
        cfg.convection.enabled && cfg.mesh.regular_centre && cfg.mesh.mode === :eulerian ||
        error("Expected a committed, fixed-grid radiation and convection interval")
    hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    function verified(file)
        p = joinpath(root,file)
        Experiment.digest(p) == hashes[file] || error("Changed reference file: $file")
        p
    end
    verified("config.toml")
    verified("boundary.toml")
    mkdir(out)
    for step in first:last
        s,c = load_checkpoint(verified(@sprintf("ck/ck_%09d.h5",step)))
        c == cfg && s.step == step && s.r == latest.r || error("Incompatible checkpoint")
        sink = _line_snapshot(s,build_old_stage(s,cfg),cfg,bc,L,s.dt_next,1.,nothing)
        for k in 1:n
            j = k+1
            sink[:has_g][j] == 1 || error("Expected positive gravity")
            a,U,sup = sink[:a_if][j],sink[:U_if][j],sink[:sup_if][j]
            w = s.w[j]
            pair(x) = (x[k]+x[j])/2
            factor = pair(s.rho)*pair(sink[:cp])*pair(s.T)*w*cfg.convection.alpha_mlt/2
            drive = factor*sup
            loss = factor*(2U*w/a)
            # Compare with the positive local mixing-length root only
            # where one exists. The time-dependent velocity is unchanged.
            z = sup > 0 ? tdc_mlt_zeta(U,sup) : missing
            row = (;step,zone=k,time_s=s.time,kap=sink[:kap_if][j],w,
                   sup,drive,loss,flux=sink[:F_conv][j],local_w=a*z,
                   efficiency_flux=drive*z/(z+2U))
            all(x -> ismissing(x) || isfinite(x),values(row)) || error("Nonfinite comparison")
            Experiment.append_row(joinpath(out,"trial.csv"),row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST OUT FIRST LAST SHELL_COUNT")
    eddy_replay(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
end
