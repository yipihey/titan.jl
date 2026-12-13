# Compare two algebraic forms of the v1 eddy flux on saved states. This
# diagnostic does not advance the solver or alter its transport coefficients.
include("cloud_pressure.jl")
using Titan.TDC: tdc_mlt_zeta

function balance_row(st,cfg,bc,w,k)
    p = pressure_probe(st,cfg,bc,w,k)
    j = k + 1
    pair(x) = (x[k]+x[j])/2
    rho,T,cp = pair(st.rho),pair(st.T),pair(w.cp_z)
    speed,a,U,ell = st.w[j],w.a_if[j],w.U_if[j],w.ell_if[j]
    sup = w.sup_if[j]
    speed >= 0 && min(a,U,ell,rho,T,cp) > 0 || error("Expected positive eddy scales")
    # B = 2 U a is a speed. At the local positive root, w²+B w = a² sup.
    # Only at that root can we substitute w²/a² for the parcel contrast.
    B = 2U*a
    factor = rho*cp*T*cfg.convection.alpha_mlt/2
    at_speed(v) = factor*v*sup*(v/(v+B))
    local_w = sup > 0 ? a*tdc_mlt_zeta(U,sup) : missing
    local_flux = ismissing(local_w) ? missing : at_speed(local_w)
    row = (;step=st.step,zone=k,time_s=st.time,rho,T,cp,ell,kap=p.kap_zone,
           speed,a,U,sup,local_acc=p.acc_eq,flux=p.flux_eq,
           loss_time_s=ell/(2B),efficiency=speed/(speed+B),
           at_speed_flux=at_speed(speed),local_w,local_flux)
    all(x -> ismissing(x) || isfinite(x),values(row)) || error("Nonfinite eddy diagnostic")
    row
end

function balance_history(root,manifest,out,first,last,n)
    hashes = Dict(file => sha for (sha,file) in split.(readlines(manifest)))
    function verify(file)
        Experiment.digest(joinpath(root,file)) == hashes[file] || error("Changed input: $file")
    end
    verify("config.toml")
    verify("boundary.toml")
    for step in first:last
        verify(@sprintf("ck/ck_%09d.h5",step))
    end
    function observe(st,cfg,bc,w)
        for k in 1:n
            Experiment.append_row(joinpath(out,"balance.csv"),balance_row(st,cfg,bc,w,k))
        end
    end
    energy_history(root,out,first,last,n;observe)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST NEW_OUT FIRST LAST SHELL_COUNT")
    balance_history(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
end
