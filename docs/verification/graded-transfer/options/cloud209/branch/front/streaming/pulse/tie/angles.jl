# Freeze the original Run 110 continuum and the two static group 2 flux rows.
include(abspath("scripts/experiment.jl"))
include(abspath("scripts/replay_tables.jl"))
using Titan, Printf
using Titan.Trbdf2: _line_snapshot
using Titan.Constants: A_RAD,C_LIGHT,L_SUN
using Titan.MultigroupRad: planck_group_fracs!,planck_dB_group_fracs!,vefq
using Titan.Residuals: build_old_stage, _resid_ws, _angular_coefficients,
                       _thin_flux_over_c, _face_tie, idx_F

function sample(st,cfg,bc,zone,out)
    L = Experiment.check_layout(st,cfg)
    old = build_old_stage(st,cfg;ir_snapshot=true)
    sink = _line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.dmn==old.dm && w.dθ==st.rho && st.F==w.Fθ && st.E==w.Eθ || error("Snapshot mismatch")
    rad = cfg.radiation
    g = 2
    T = bc.T_rad_outer>=0 ? bc.T_rad_outer : rad.t_cmb
    bath = A_RAD*T^4*planck_group_fracs!(zeros(L.ng),T,L.ng,rad.edges_ev)[g]
    dipole = (4/3)*A_RAD*T^4*planck_dB_group_fracs!(zeros(L.ng),T,L.ng,rad.edges_ev)[g]
    for k in 1:st.nz
        chi,S = _angular_coefficients(st.rho[k],st.T[k],st.E[g,k],w.chi_m[g,k],
                                     w.kap_P[g,k],w.emiss[g,k],w.sig_s_m[g,k],nothing)
        Experiment.append_row(joinpath(out,"medium.csv"),(;st.step,k,r=st.r[k+1],chi,S))
    end
    j = zone+1
    h = w.h_edd[g,j]
    f1,f2 = w.f_edd[g,zone],w.f_edd[g,j]
    q = vefq(f1,f2,st.r[j-1],st.r[j],st.r[j+1],true)
    E1,E2 = st.E[g,zone],st.E[g,j]
    A = w.Aθ[j]
    depth = 0.5*(w.dmθ[zone]+w.dmθ[j])*w.avchi[g,j]/A
    wt = _face_tie(w,g,j,rad)
    thin = _thin_flux_over_c(h,E1,E2)-st.u[j]*dipole/C_LIGHT
    moment = (f1*E1/q-q*f2*E2)/depth
    scale = A*C_LIGHT/L_SUN
    actual = st.F[g,j]/C_LIGHT
    residual = (1-wt)*depth*(actual-moment)+wt*(actual-thin)
    row = sink[:residual][(j-1)*L.neqn+idx_F(L,g)]/A
    abs(residual-row)<=32eps(Float64)*maximum(abs,(E1,E2,depth*actual,thin)) ||
        error("Flux row differs at step $(st.step)")
    static = ((1-wt)*depth*moment+wt*thin)/((1-wt)*depth+wt)
    Experiment.append_row(joinpath(out,"faces.csv"),(;st.step,zone,bath,h,wt,depth,
        thin=thin*scale,moment=moment*scale,static=static*scale,actual=actual*scale))
end

function main(lit,root,out)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One CPU")
    replay_tables(lit,root)
    (;cfg,bc) = Experiment.restore(root)
    cfg.radiation.edges_ev[1:2]==[0.7551,11.2] && bc.rad_outer==:cmb || error("Wrong setup")
    mkdir(out)
    for line in Iterators.drop(eachline(joinpath(@__DIR__,"..","maxima.csv")),1)
        k,observer,step = parse.(Int,split(line,',')[1:3])
        observer==125 || continue
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        st,c = load_checkpoint(path)
        c==cfg && st.step==step && st.r[1]==0 || error("Wrong state")
        sample(st,cfg,bc,k+1,out)
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step,sha256=Experiment.digest(path)))
    end
end
main(ARGS...)
