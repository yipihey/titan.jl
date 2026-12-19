# Compare instantaneous turbulent diffusion in the velocity and energy
# equations. Supply a solver with --project and a verified cloud interval.
using Titan
using Titan.Residuals: _resid_ws
using Titan.TDC: TDCGeom, TDCBack, TDCPar, tdc_F!, tdc_exchange
using Printf: @sprintf
include("experiment.jl")
include("verified_cloud.jl")

function diffusion_rates(s,cfg,L,sink)
    ws = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    ws.F_conv == sink[:F_conv] && ws.wθ == s.w && ws.dθ == s.rho &&
        ws.rθ == s.r && all(ws.has_g_tdc[2:end-1]) ||
        error("Inconsistent convection snapshot")
    # Isolate diffusion by evaluating at identical old and new states
    # with zero background flow, zero pressure work and no local source.
    # Keep the actual densities, mixing lengths, areas and dual masses.
    G = TDCGeom(s.nz,s.r,ws.Azθ,ws.dmn,ws.dmn,zeros(s.nz+1),zeros(s.nz))
    B = TDCBack(ws.a_if,ws.U_if,ws.sup_if,ws.ell_if,s.rho,ws.ell_z)
    p = TDCPar(A_s=0.,A_d=0.,α_t=cfg.convection.alpha_t)
    F = similar(s.w)
    tdc_F!(F,s.w,s.w,G,B,1.,p)
    Q,parts = tdc_exchange(s.w,s.w,G,B,1.,p)
    # The fixed endpoints have no time derivative. All other rows
    # give -dw/dt when the residual is evaluated over one second.
    acc = -F
    acc[1] = acc[end] = 0.
    mass = ([0.;ws.dmn] + [ws.dmn;0.])/2
    change = 2 .* mass .* s.w .* acc
    power = parts.Fd
    gap = change + Q
    all(v -> all(isfinite,v),(change,power,gap,acc)) || error("Invalid diffusion rates")
    (;acc,mass,change,power,gap)
end

function audit(root,manifest,out,first,last,n)
    trial_replay(root,manifest,out,first,last,n) do s,cfg,bc,L,sink
        d = diffusion_rates(s,cfg,L,sink)
        for k in 1:n
            j = k+1
            row = (;step=s.step,zone=k,time_s=s.time,w=s.w[j],dual_g=d.mass[j],
                   diffusion=d.acc[j],power_from_w=d.change[j],inward_edge=d.power[k],
                   outward_edge=d.power[j],gap=d.gap[j],flux=sink[:F_conv][j])
            Experiment.append_row(joinpath(out,"diffusion.csv"),row)
        end
        total = (;step=s.step,time_s=s.time,total_power=sum(d.change),
                 absolute_gap=sum(abs,d.gap),gross_power=sum(abs,d.change)+2sum(abs,d.power),
                 centre=d.power[1],surface=d.power[end],min_w=minimum(s.w))
        Experiment.append_row(joinpath(out,"totals.csv"),total)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST NEW_OUT FIRST LAST SHELL_COUNT")
    audit(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
end
