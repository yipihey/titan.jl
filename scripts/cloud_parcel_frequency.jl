# Independent complex solve on archived gas Jacobians. No time evolution.
include("cloud_parcel_limits.jl")
using LinearAlgebra: I
using Titan.Constants: G_NEWTON
using Titan.PrimordialNet: I_H2

function independent_gas(d,omega)
    # Lift the same Float64 derivatives, then solve both density and
    # temperature columns with Julia's generic complex factorization.
    S = BigFloat.(d.dS)
    X = (Complex{BigFloat}(0,omega)*I - S[:,3:end]) \ S[:,1:2]
    p,u = BigFloat.(d.dp),BigFloat.(d.du)
    rho,P = BigFloat(d.ρ),BigFloat(d.p)
    pr,pt = transpose(p[3:end])*X
    er,et = transpose(u[3:end])*X
    pr += p[1]
    pt += p[2]
    er += u[1]
    et += u[2]
    # Differentiate enthalpy along constant gas pressure. Separate
    # explicit composition terms at the same total density derivative.
    dr = -pt/pr
    base = u[2] + (u[1] - P/rho^2)*dr
    chem = u[3:end] .* (X[:,2] .+ dr .* X[:,1])
    cp = base + sum(chem)
    gamma = rho/P * (pr + pt*(P/rho^2-er)/et)
    scalar(z) = Float64(real(z))
    (;cp_ref=scalar(cp),gamma_ref=scalar(gamma),base=scalar(base),
      h2=scalar(chem[I_H2]),others=scalar(sum(chem)-chem[I_H2]))
end

function frequency_check(tables,root,pin,out,step)
    verify_cloud_inputs(root,pin,[step])
    _,cfg,bc = Experiment.restore(root)
    replay_tables(tables,cfg)
    st = archived_cloud_state(root,cfg,step)
    all(iszero,st.w) && iszero(cfg.convection.fb_eps) || error("Expected stationary eddies")
    L = Experiment.check_layout(st,cfg)
    (;w) = gas_endpoint(st,cfg,bc,L,st.nz-1)
    mkdir(out)
    for k in 1:st.nz
        p = parcel(w,k,cfg,bc.ext_halo,L.ng,L.ns)
        tff = sqrt(3π/(32G_NEWTON*st.rho[k]))
        for omega in (0.,inv(tff))
            gas = lresp(p.d,omega;include_rad=false)
            ref = setprecision(BigFloat,256) do
                independent_gas(p.d,omega)
            end
            row = (;step,zone=k,tff,omega,gamma=gas.gam1,gas.cp,ref...)
            all(isfinite,values(row)) || error("Nonfinite response")
            Experiment.append_row(joinpath(out,"frequency.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,[step])
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected TABLES RUN PIN NEW_OUT STEP")
    frequency_check(ARGS[1:4]...,parse(Int,ARGS[5]))
end
