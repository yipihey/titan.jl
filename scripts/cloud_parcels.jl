# Frozen-state limits of parcel thermodynamics, using the same inputs as
# cloud_convection.jl. No state update or change of the radiation field.
include("cloud_convection.jl")
include("parcel_response.jl")

function inspect_parcels(out,s,cfg,bc,sink)
    L = EqLayout(cfg)
    cfg.convection.fb_eps == 0 && L.ng > 0 && L.ns > 0 && bc.ext_halo !== nothing ||
        error("Expected coupled cloud with exact convective complementarity")
    ws = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    ws.dθ == s.rho && ws.Tθ == s.T && ws.wθ == s.w && ws.F_conv == sink[:F_conv] ||
        error("Workspace differs from the saved endpoint")
    par = _tdc_par(cfg)
    props = [parcel(ws,k,cfg,bc.ext_halo,L.ng,L.ns) for k in 1:s.nz]
    # Measure the instantaneous velocity tendencies, first advection alone,
    # then advection plus turbulent diffusion. Identical input states cancel
    # the time term. One second converts the residual directly to acceleration.
    G = TDCGeom(s.nz,ws.rθ,ws.Azθ,ws.dmn,ws.dmn,ws.dmdt,ws.dVdt_tdc)
    B = TDCBack(ws.a_if,ws.U_if,ws.sup_if,ws.ell_if,ws.dθ,ws.ell_z)
    function transport(α_t)
        q = TDCPar(A_s=0.,A_d=0.,α_t=α_t)
        F = similar(s.w)
        tdc_F!(F,s.w,s.w,G,B,1.,q)
        -F
    end
    adv = transport(0.)
    dif = transport(par.α_t) .- adv
    for k in 1:s.nz-1
        j = k+1
        a,b = props[k],props[j]
        full = face_response(ws,k,a.full,b.full,cfg,bc.ext_halo,par)
        gas = face_response(ws,k,a.gas,b.gas,cfg,bc.ext_halo,par)
        full.flux == sink[:F_conv][j] && full.sup == sink[:sup_if][j] ||
            error("Face $j failed the original response check")
        row = (;step=s.step,zone=k,face=j,r_cm=s.r[j],omega_s=a.ω,
            cp=a.full.cp,gas_cp=a.gas.cp,delta=a.full.del,gas_delta=a.gas.del,
            w=s.w[j],adv=adv[j],diffusion=dif[j],full.local_acc,gas_local_acc=gas.local_acc,
            full.sup,gas_sup=gas.sup,full.loss,gas_loss=gas.loss,full.flux,gas_flux=gas.flux)
        Experiment.append_row(joinpath(out,"parcels.csv"),row)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    inspect_cloud(ARGS[1:3]...,parse.(Int,ARGS[4:end]);observe=inspect_parcels)
end
