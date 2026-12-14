# Loaded by replay.jl. Copy the quantities used by the residual while its
# workspace is current. Leave the independent power identity to Python.
using Titan.Residuals: _tdc_par
using Titan.TDC: TDCGeom, TDCBack, tdc_exchange, tdc_gas_exchange, tdc_local

function stage_power(out,point,st,old,cfg,bc,L,dt,theta)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    par = _tdc_par(cfg)
    g = TDCGeom(st.nz,w.rθ,w.Azθ,w.dmn,old.dm,w.dmdt,w.dVdt_tdc)
    b = TDCBack(w.a_if,w.U_if,w.sup_if,w.ell_if,w.dθ,w.ell_z)
    Q,parts = tdc_exchange(w.wn,old.w,g,b,dt,par;Ptc=w.Ptθ,wθ=w.wθ)
    isequal(tdc_gas_exchange(Q),sink[:Q_gas]) && w.F_tdc==sink[:F_tdc] &&
        w.wn==st.w && w.Ptθ==sink[:P_turb] || error("Inconsistent turbulent exchange")
    for k in 1:st.nz
        row = (;point,k,dt,old_m=old.dm[k],new_m=w.dmn[k],mass=w.dmθ[k],
               volume_rate=w.dVdt_tdc[k],pressure=w.Ptθ[k],gas=w.Q_gas[k],
               adv=parts.Fe[k],dif=parts.Fd[k])
        Experiment.append_row(joinpath(out,"zones.csv"),row)
    end
    for j in 1:st.nz+1
        v,a,U,sup,ell = w.wθ[j],w.a_if[j],w.U_if[j],w.sup_if[j],w.ell_if[j]
        active = 1<j<=st.nz
        rate = active ? tdc_local(v,a,U,sup,ell,par) : 0.
        buoy = active ? par.A_s*a*a*(sup-2U*v/a)/ell : 0.
        row = (;point,j,old_w=old.w[j],new_w=w.wn[j],speed=v,mdot=w.dmdt[j],
               rate,buoy,equation=w.F_tdc[j],power=Q[j],storage=parts.dedt[j],work=parts.pdv[j],
               luminosity=face_area(w.rθ[j],true)*w.F_conv[j])
        Experiment.append_row(joinpath(out,"faces.csv"),row)
    end
end

function inspect_power(out,before,stage,after,cfg,bc,L,info,ledger)
    n = build_old_stage(before,cfg)
    s = combine_bdf2_old(before,stage,cfg;bc,old_n=n)
    s===nothing && error("Invalid BDF2 history")
    stage_power(out,:tr,stage,n,cfg,bc,L,GAMMA*info.dt_used,0.5)
    stage_power(out,:bdf,after,s,cfg,bc,L,C2*info.dt_used,1.)
end
