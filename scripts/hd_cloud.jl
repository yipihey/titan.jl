# Offline energy and exchange-rate sensitivity at archived abundances.
include("graded_reference.jl")
include("hd_spectrum.jl")

function hd_startup(st,cfg)
    (;T,d) = reference_composition(st,cfg,1)
    edges = cfg.radiation.edges_ev
    ng = size(st.E,1)
    g = R.get_photo_table(ng,edges).g_ir
    b = zeros(ng)
    R.planck_group_fracs!(b,T,ng,edges)
    cfg.microphysics.include_h2_ali || error("Expected separate H₂ transfer")
    loss,(emit,_) = R._molecular_ir(T,d,d.ne,st.E[g,1],b[g],false,true)
    # Contributions to d(xHD)/dt at the instant of sampling.
    fr,nx = Titan.PrimordialNet._hd_exchange(T,d.nD,d.nDp,d.nHD,d.nH,d.nHp,d.nH2)
    (;step=st.step,time=st.time,lo=st.time_lo,T,xHD=st.x_chem[R.I_HD,1],
      lte=Titan.PrimordialNet.hd_lte(T),low=d.nH*Titan.PrimordialNet.hd_low(T),
      nHD=d.nHD,
      charged=fr/d.nD_tot,neutral=nx/d.nD_tot,emit,loss)
end

function cloud_shift(st,cfg,k,levels)
    (;rho,T,d,par) = reference_composition(st,cfg,k)
    zHD = hd_moments(levels,T)
    z2 = exp(Gas.lnZ_H2(T,0.;par))
    ratios = hd_ratios(T,z2,zHD.z)
    dx = d.nHD*(zHD.energy-first(Gas._h2_ep(T,0.;par)))
    db = -(d.nD+d.nHD)*K_BOLTZ*D_THRESHOLD_K
    heavy = d.nH+d.nHp+d.nH2+d.nHe+d.nHep+d.nHepp+d.nD+d.nDp+d.nHD
    scale = 1.5*heavy*K_BOLTZ*T
    shift(t) = free_shift(t,d.nD,d.nHD,levels,par)
    du = shift(T)-T*ForwardDiff.derivative(shift,T)
    q = d.nHD*d.nH/(d.nD*d.nH2)
    cx = hd_k50(T)/hd_k51(T)
    target_cx = ((M_D-M_E)*M_H/(M_P*M_D))^1.5*exp(-D_THRESHOLD_K/T)
    (;k,T,rho,xDp=st.x_chem[R.I_DP,k],xHD=st.x_chem[R.I_HD,k],q,
      ratios.bound,ratios.neutral,ratios.charged,cx,target_cx,
      excitation=dx/rho,binding=db/rho,change=du/rho,relative=du/scale,
      check=(du-(dx+db))/scale)
end

function cloud_hd(lit,dir,root,out,steps...)
    replay_tables(lit,root)
    levels = hd_inputs(dir).bound
    _,cfg,_ = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.h2_spectrum==:racppk && cfg.microphysics.include_deuterium ||
        error("Expected RACPPK and deuterium")
    mkdir(out)
    for step in 0:166
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        c==cfg && st.step==step || error("Wrong startup checkpoint")
        Experiment.append_row(joinpath(out,"startup.csv"),hd_startup(st,cfg))
    end
    for arg in steps
        step = parse(Int,arg)
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        c==cfg && st.step==step && st.nnuc==R.NNUC_NS || error("Wrong checkpoint")
        rows = [cloud_shift(st,cfg,k,levels) for k in 1:st.nz]
        all(r->all(isfinite,values(r)),rows) || error("Nonfinite diagnostics")
        if step==0
            all(r->r.xDp==1e-4 && r.xHD==1e-5,rows) || error("Unexpected z19 IC")
        end
        worst = maximum(r->abs(r.check),rows)
        for row in unique([first(rows),argmax(r->abs(r.relative),rows)])
            Experiment.append_row(joinpath(out,"cloud.csv"),(;step,row...,worst))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && cloud_hd(ARGS...)
