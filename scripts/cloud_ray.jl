# Response of the intensity at the origin to a change of central temperature.
# Independent, piecewise-constant formal sweep using the existing group
# coefficients. No change to the transport, fluid or parcel equations.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("cloud_edge.jl")
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_group_fracs!
using Titan.MultigroupOpacity: vef_source

# Work in units of 4πI/c. Keep even a sub-ulp change separate from the
# incident field. Use the attenuated incident beam for thick cells to
# avoid cancellation when the source is much fainter than the incident beam.
function ray_segment(incident,source,tau)
    tau >= 0 || error("Negative or invalid optical depth")
    absorbed = -expm1(-tau)
    (;added=source*absorbed,removed=incident*absorbed,
      outgoing=source*absorbed+incident*exp(-tau))
end

function ray_cell(ws,s,g,k,incident)
    rho = s.rho[k]
    width = s.r[k+1]-s.r[k]
    tau = rho*width*ws.chi_m[g,k]
    S = vef_source(ws.emiss[g,k],ws.kap_P[g,k],ws.sig_s_m[g,k],
                   s.E[g,k],rho,s.T[k])
    segment = ray_segment(incident,(4π/C_LIGHT)*S,tau)
    # Instantaneous local transfer to the energy row, integrated for
    # one light crossing. Separate the extra line term in that row.
    emitted = rho*ws.emiss[g,k]*(width/C_LIGHT)
    absorbed = rho*ws.kap_E[g,k]*s.E[g,k]*width
    line = ws.Λ_line[g,k]*(width/C_LIGHT)
    (;tau,segment...,emitted,absorbed,line)
end

function incident_ray(ws,s,cfg,bc,ng)
    bc.rad_outer == :cmb && bc.rad_inner == :reflect || error("Expected a CMB bath")
    T = bc.T_rad_outer >= 0 ? bc.T_rad_outer : cfg.radiation.t_cmb
    T>0 || error("Expected a positive bath temperature")
    J = zeros(ng)
    planck_group_fracs!(J,T,ng,cfg.radiation.edges_ev)
    J .*= A_RAD*T^4
    for k in s.nz:-1:2, g in 1:ng
        J[g] = ray_cell(ws,s,g,k,J[g]).outgoing
    end
    J
end

function ray_derivative(lo,hi,h)
    # Difference the emission and the attenuation separately. The constant
    # incident intensity cancels analytically, including in transparent gas.
    change(key) = (getproperty(hi,key)-getproperty(lo,key))/(2h)
    (;formal=change(:added)-change(:removed),
      continuum=change(:emitted)-change(:absorbed),extra_line=change(:line))
end

function ray_probe(s,cfg,bc,L,out)
    ws = gas_endpoint(s,cfg,bc,L,2).w
    Experiment.append_row(joinpath(out,"edge.csv"),edge_probe(ws,s,cfg,L))
    J = incident_ray(ws,s,cfg,bc,L.ng)
    cells(w,state) = [ray_cell(w,state,g,1,J[g]) for g in 1:L.ng]
    centre = cells(ws,s)
    tlight = s.r[2]/C_LIGHT
    gas = ws.pθ[1]
    eq = A_RAD*s.T[1]^4
    scratch = deepcopy(s)
    function sample(x)
        scratch.T[1] = s.T[1]*(1+x)
        w = gas_endpoint(scratch,cfg,bc,L,2).w
        (cells(w,scratch),w.pθ[1])
    end
    for h in (2.0^-12,2.0^-13,2.0^-14)
        lo,pl = sample(-h)
        hi,ph = sample(h)
        deriv = ray_derivative.(lo,hi,h)
        for g in 1:L.ng
            row = (;step=s.step,h,group=g,incident=J[g],evolved=s.E[g,1],
                   centre[g]...,deriv[g]...)
            all(isfinite,values(row)) || error("Nonfinite ray result")
            Experiment.append_row(joinpath(out,"groups.csv"),row)
        end
        formal = sum(d.formal for d in deriv)
        continuum = sum(d.continuum for d in deriv)
        line = sum(d.extra_line for d in deriv)
        p_slope = (ph-pl)/(2h)
        row = (;step=s.step,h,T_K=s.T[1],rho=s.rho[1],dt_s=s.dt,tlight,gas,p_slope,
               evolved=sum(s.E[:,1]),origin=sum(r.outgoing for r in centre),eq,
               formal,continuum,line,fraction_eq=formal/(4eq),
               pressure_ratio=formal/(3p_slope))
        all(isfinite,values(row)) || error("Nonfinite central response")
        Experiment.append_row(joinpath(out,"response.csv"),row)
    end
    scratch.T[1] = s.T[1]
    isequal(s,scratch) || error("Changed another field during ray probe")
end

function ray_history(root,manifest,out,steps)
    trial_replay(root,manifest,out,steps,2) do s,cfg,bc,L,sink
        ray_probe(s,cfg,bc,L,out)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=4 || error("Expected RUN MANIFEST NEW_OUT STEP [STEP ...]")
    ray_history(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
end
