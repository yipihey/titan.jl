# Instantaneous fixed-face velocity derivative from the two conservative
# equations. Supply the project that produced the archived states.
include("experiment.jl")
include("verified_cloud.jl")
using Titan
using Titan.Residuals: _resid_ws
using Titan.MeshMotion: face_area

function face_velocity_rate(s,cfg,L,sink,k)
    cfg.mesh.geometry === :spherical && cfg.mesh.mode === :eulerian &&
        !cfg.hydro.hydrostatic && 1 <= k < s.nz || error("Expected an interior fixed face")
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    w.rθ == s.r && w.uθ == s.u && w.dθ == s.rho && w.dmn == sink[:dm] ||
        error("Expected a zero-increment endpoint evaluation")
    j = k+1
    mass = (w.dmn[k]+w.dmn[j])/2
    u = s.u[j]
    R = sink[:residual]
    # With zero time terms, -R gives the semidiscrete RHS in cgs.
    mdot(i) = -R[(i-1)*L.neqn + L.id]
    for i in (k,j)
        mdot(i) == w.dmdt[i]-w.dmdt[i+1] || error("Continuity and mass fluxes disagree")
    end
    dual_rate = (mdot(k)+mdot(j))/2
    momentum = -R[k*L.neqn+L.iu]/mass
    a = sink[:momentum]
    momentum == a.net[k] || error("Momentum diagnostic disagrees with residual")
    # d(Mu)/dt = M du/dt + u dM/dt. Here du/dt is at a fixed radius.
    correction = -u*dual_rate/mass
    velocity = momentum+correction
    # Compare the implemented pressure sum to subtracting gas and turbulent
    # pressures separately. This tests only the last arithmetic operations.
    p,t = w.pθ,w.Ptθ
    area = face_area(s.r[j],true)
    pressure = area*((p[k]+t[k])-(p[j]+t[j]))/mass
    pressure == a.pressure[k] || error("Pressure diagnostic disagrees with residual")
    separate = area*((p[k]-p[j])+(t[k]-t[j]))/mass
    row = (;step=s.step,time_s=s.time,face=k,radius_cm=s.r[j],dual_g=mass,u_cm_s=u,
           dual_g_s=dual_rate,momentum_per_mass=momentum,mass_term=correction,
           du_dt=velocity,gravity=a.gravity[k],pressure,pressure_separate=separate,
           du_dt_separate=velocity+(separate-pressure))
    all(isfinite,values(row)) || error("Nonfinite velocity budget")
    row
end

function velocity_history(root,manifest,out,steps,face)
    trial_replay(root,manifest,out,steps,face) do s,cfg,bc,L,sink
        row = face_velocity_rate(s,cfg,L,sink,face)
        Experiment.append_row(joinpath(out,"velocity.csv"),row)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN PREFIX_SHA256 NEW_DIR FIRST LAST FACE")
    velocity_history(ARGS[1],ARGS[2],ARGS[3],parse(Int,ARGS[4]):parse(Int,ARGS[5]),parse(Int,ARGS[6]))
end
