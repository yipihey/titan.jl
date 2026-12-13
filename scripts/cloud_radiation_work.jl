# Compare the central IR energy row on the same accepted states in two
# solvers. Report all terms as outward energy flux per first-face area.
include("thin_flux.jl")
using Titan.Residuals: idx_E, _resid_ws
using Titan.MultigroupRad: vefq, planck_group_fracs!
using Printf: @sprintf

function central_ir(st,prior,cfg,bc)
    (;L,R,χ,T,dipole) = thin_snapshot(st,cfg,bc)
    w = _resid_ws(Float64, st.nz,L.ng,L.ns,st.nnuc)
    cfg.mesh.mode == :eulerian && st.r[1] == 0 && st.u[2] > 0 && T > 0 &&
        st.E == w.Eθ && st.F == w.Fθ && st.u == w.ur ||
        error("Expected outflow in a fixed central shell")
    r,u = st.r[2], st.u[2]
    A = face_area(r,true)
    m,n = w.dmθ[1],w.dmθ[2]
    E,other = st.E[1,1],st.E[1,2]
    f,h = w.f_edd[1,1],w.f_edd[1,2]
    qs = vefq(f,h,st.r[1],r,st.r[3],true)
    tau = (r*st.rho[1]*χ[1,1] + (st.r[3]-r)*st.rho[2]*χ[1,2])/2
    flux_tie_weight(tau,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi) == 1 ||
        error("Expected the full thin flux constraint")
    left,right = f*E/qs, qs*h*other
    centred = u*(n*left+m*right)/(m+n)
    donor = u*left
    # The van Leer slope vanishes in shell one. At the origin the
    # area vanishes, and there is no pressure acceleration work.
    flux = st.F[1,2]
    advect = u*E
    bath = planck_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)
    edge = u*(dipole[1]-(4/3)*(A_RAD*T^4*bath[1]))
    drag = 0.5*m*u*w.chi_mom[1,2]*flux/C_LIGHT/A
    volume = w.dVθ[1]
    exchange = ((C_LIGHT*w.kap_E[1,1]*E-w.emiss[1,1])*m - w.Λ_line[1,1]*volume)/A
    total = R[idx_E(L,1)]/A
    measured = (prior.E[1,1]-E)/st.dt * (volume/A)
    work = total - (flux + advect + edge + drag + exchange)
    scale = abs(total)+abs(flux)+abs(advect)+abs(edge)+abs(drag)+abs(exchange)
    (;step=st.step, time_s=st.time, dt_s=st.dt, E, other, u, tau, flux, advect,
      edge, drag, exchange, work, centred, donor, total, measured, scale)
end

function work_audit(dir,first,last,out)
    latest,cfg,bc = Experiment.restore(dir)
    1 <= first <= last <= latest.step && !ispath(out) || error("Bad interval or existing output")
    function load(k)
        st,c = load_checkpoint(joinpath(dir,"ck",@sprintf("ck_%09d.h5",k)))
        c == cfg && st.step == k || error("Wrong checkpoint at step $k")
        st
    end
    prior = load(first-1)
    for k in first:last
        st = load(k)
        prior.r == st.r && prior.time < st.time == prior.time + st.dt || error("Inconsistent transition")
        row = central_ir(st,prior,cfg,bc)
        all(isfinite,values(row)) || error("Nonfinite fields at step $k")
        Experiment.append_row(out,row)
        prior = st
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected RUN FIRST LAST NEW_CSV")
    work_audit(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]),ARGS[4])
end
