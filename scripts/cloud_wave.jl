# Fixed-density and fixed-composition temperature probes at an interior face.
# Work entirely on checkpoint copies and keep the evolved radiation field.
include("cloud_energy.jl")
include("verified_cloud.jl")
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_dB_group_fracs!

function wave_source(s,cfg,bc,L,i,change)
    scratch = copy(s)
    scratch.T[i] *= 1+change
    w = gas_endpoint(scratch,cfg,bc,L,i).w
    # The line source here belongs to the group equations. The separate
    # nonlocal H2 cooling in the gas equation is not a continuum source.
    source(g) = (w.emiss[g,i]-C_LIGHT*w.kap_E[g,i]*s.E[g,i])*s.rho[i]
    (;pg=w.pθ[i],eg=w.en[i]*s.rho[i],q=source.(1:L.ng),line=copy(w.Λ_line[:,i]))
end

function wave_probe(root,manifest,out,last,k)
    verify_cloud_inputs(root,manifest,1,last)
    st,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(st,cfg)
    1<=k<st.nz-1 && last<=st.step || error("Expected interior pair and saved states")
    mkdir(out)
    for step in 1:last
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        c==cfg && s.step==step && s.r==st.r || error("Unexpected state")
        w = gas_endpoint(s,cfg,bc,L,k+1).w
        ell,dr = w.ell_if[k+1],w.rcθ[k+1]-w.rcθ[k]
        for i in k:k+1
            weights = zeros(L.ng)
            planck_dB_group_fracs!(weights,s.T[i],L.ng,cfg.radiation.edges_ev)
            for g in 1:L.ng
                row = (;step,zone=i,group=g,rho=s.rho[i],T=s.T[i],ell,dr,speed=s.w[k+1],
                       lte=4*A_RAD*s.T[i]^4,weight=weights[g],E=s.E[g,i],
                       absorption=w.kap_E[g,i],scatter=w.sig_s_m[g,i],transport=w.chi_m[g,i],
                       eddington=w.f_edd[g,i],c=C_LIGHT)
                all(isfinite,values(row)) || error("Invalid group data")
                Experiment.append_row(joinpath(out,"groups.csv"),row)
            end
        end
        # Each call overwrites the shared residual workspace.
        for i in k:k+1,h in (2.0^-12,2.0^-13)
            a,b = (wave_source(s,cfg,bc,L,i,x) for x in (-h,h))
            for g in 1:L.ng
                row = (;step,zone=i,group=g,h,pg=(b.pg-a.pg)/(2h),eg=(b.eg-a.eg)/(2h),
                       continuum=(b.q[g]-a.q[g])/(2h),line=(b.line[g]-a.line[g])/(2h))
                all(isfinite,values(row)) || error("Invalid source slope")
                Experiment.append_row(joinpath(out,"slopes.csv"),row)
            end
        end
    end
    verify_cloud_inputs(root,manifest,1,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    wave_probe(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
