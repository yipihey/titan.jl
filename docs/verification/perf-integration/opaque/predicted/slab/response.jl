# Frozen optical angular response. This does not advance or edit the checkpoint.
include(abspath("scripts/graded_line_options.jl"))
using Titan.Constants: C_LIGHT, A_RAD
using Titan.MultigroupRad: planck_group_fracs!
using Titan.BezierVEF: bezier_eddfac!
using Titan.Residuals: _angular_coefficients, _face_tie

function response(lit,root,out)
    replay_tables(lit,root)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    st,cfg = load_checkpoint(joinpath(root,"ck/ck_000005324.h5"))
    L = Experiment.check_layout(st,cfg)
    g,n = 2,st.nz
    dt = GAMMA*st.dt_next
    snap = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,dt,0.5,nothing)
    w = _resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
    chi,src = zeros(n),zeros(n)
    for k in 1:n
        chi[k],src[k] = _angular_coefficients(w.dθ[k],w.Tθ[k],w.Eθ[g,k],
            w.chi_m[g,k],w.kap_P[g,k],w.emiss[g,k],w.sig_s_m[g,k],nothing)
    end
    b = zeros(L.ng)
    planck_group_fracs!(b,bc.T_rad_outer,L.ng,cfg.radiation.edges_ev)
    bath = A_RAD*bc.T_rad_outer^4*b[g]*C_LIGHT/(4π)
    @assert st.step==5324 && bc.T_rad_inner==0 && bc.rad_outer==:cmb
    function sweep(s)
        local f,h = zeros(n),zeros(n+1)
        bezier_eddfac!(f,h,w.rθ,chi,s;I_in=0.,I_out=bath,
                       inner_reflect=bc.rad_inner==:reflect,outer_reflect=false,spherical=true)
        f,h
    end
    f,h = sweep(src)
    @assert f==snap[:f_edd][g,:] && h==snap[:h_edd][g,:]
    for source in (121,122,123,124,130,150), fraction in (0.01,0.005)
        trial = copy(src)
        trial[source] *= 1+fraction
        @assert trial[source]!=src[source]
        ft,ht = sweep(trial)
        @assert h==snap[:h_edd][g,:] && f==snap[:f_edd][g,:]
        for k in source+1:n-1
            j = k+1
            travel = (w.rθ[j]-w.rθ[source+1])/C_LIGHT
            tie = _face_tie(w,g,j,cfg.radiation)
            row = (;source,fraction,strength=src[source],k,travel,dt,tie,h=h[j],dh=ht[j]-h[j],f=f[k],df=ft[k]-f[k])
            Experiment.append_row(out,row)
        end
    end
end
response(ARGS...)
