# Independent flux sums. Keep the same cross sections, tabulated coefficients
# and equilibrium constants, but bypass _scx, Cramer's rule and the scaled
# source differences. Evaluate reverse products in 256-bit arithmetic.
include("compare_molecular_inventory.jl")

function balances(x,r)
    (;d,E,T,pt,interval)=x
    dt,outer,width=interval
    h,e,m,hm,mp=BigFloat.((r.h,r.e,r.m,r.ions.nHm,r.ions.nH2p))
    p=BigFloat(d.nHp)
    eq=Net.equilibrium_constants(T,r.m,r.h,d.nHp,d.nHe,d.nHep,d.nHepp,r.e)
    kh,km,ka,kp=exp.(BigFloat.((eq.lnK_H,eq.lnK_H2,eq.lnK_Hm,eq.lnK_H2p)))
    kd=exp(BigFloat(eq.lnK_H2_noexp)-BigFloat(Net.D0_HD_ERG)/(Net.K_BOLTZ*T))
    function bath(g)
        lo=pt.lo_ev[g]*Net.EV_ERG/(Net.K_BOLTZ*T)
        hi=pt.hi_ev[g]*Net.EV_ERG/(Net.K_BOLTZ*T)
        BigFloat(Net.A_RAD*T^4)*Net.planck_frac_scaled(lo,hi)*exp(-BigFloat(lo))
    end

    acc=Net._milne_acc_from_table(pt,T,pt.σ_hm,Net.CHI_HM_ERG)
    attach=(acc*h*eq.f1_H*e*exp(-BigFloat(eq.lnK_Hm1_noexp)),r.ions.Γ_hm_eff*hm)
    ad=Net.k_hm_assoc(T) .* (h*hm,m*e*km/ka)
    mn=Net.k_hm_mutneut(T) .* (hm*p,h^2*kh/ka)
    ed=Net.k_hm_edetach(T) .* (e*hm,h*e^2/ka)
    hd=Net.hd_k56(T) .* (d.nD*hm,d.nHD*e*kd/ka)
    conv=Net.k_hm_hp_h2p(T) .* (hm*p,mp*e*kp/ka)
    ra=Net.k_h2p_radassoc(T) .* (h*p,mp*kp*E[pt.g_opt]/bath(pt.g_opt))
    ct=6.4e-10 .* (mp*h,m*p*km/kp)
    dr=Net.k_h2p_dr(T) .* (mp*e,h^2*kh/kp)
    net(pair)=pair[1]-pair[2]
    norm(pairs...)=sum(sum,pairs)
    minus=net(attach)-net(ad)-net(mn)-net(ed)-net(hd)-net(conv)
    plus=net(ra)+net(conv)-net(ct)-net(dr)
    proton=net(ct)-net(mn)-net(conv)-net(ra)
    electron=net(ad)+net(ed)+net(hd)+net(conv)-net(attach)-net(dr)
    reduced=-net(mn)-net(dr)

    # Use the exact guarded neutral density of the evolving code.
    q=Net._neutral_h2(T,merge(d,(;nH2=r.m)),r.h,r.e,eq,E,pt,outer+width*r.m,
                      r.ions.Btot,Float64)
    hmol=BigFloat(q.nH_mol)
    three=q.R_3b_neu .* (hmol^2,km*m)
    impact=(q.ke_d*e) .* (hmol^2/km,m)
    lw=q.c_lw_eff .* (bath(pt.g_lw)*hmol^2/km,E[pt.g_lw]*m)
    fr=(Net.hd_k52(T)*d.nDp*m,Net.hd_k53(T)*d.nHD*p)
    nx=(Net.hd_k54(T)*d.nD*m,Net.hd_k55(T)*d.nHD*h)
    time=(m/dt,BigFloat(d.nH2)/dt)
    molecular=sum(net,(ad,ct,three,impact,lw))-net(fr)-net(nx)-net(time)
    gas=norm(attach,ad,mn,ed,hd,conv,ra,ct,dr)
    err=(minus=abs(minus)/norm(attach,ad,mn,ed,hd,conv),plus=abs(plus)/norm(ra,conv,ct,dr),
         h2=abs(molecular)/norm(ad,ct,three,impact,lw,fr,nx,time),
         hp=abs(proton-reduced)/gas,electron=abs(electron-reduced)/gas)
    (;map(Float64,err)...,proton=Float64(proton),reduced=Float64(reduced),
      positive=Float64(norm(mn,dr)),turnovers=Float64(abs(reduced)*dt/p))
end

function check(path,series)
    @assert !ispath(path) && precision(BigFloat)==256
    replay(series) do n,k,x,trace
        (;T,d,E,b,pt,interval)=x
        r=MI.solve(T,d,E,b,pt;include_D=true,interval)
        a=balances(x,r)
        @assert all(isfinite,values(a))
        Experiment.append_row(path,(;step=n,k,a...))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    check(ARGS...)
end
