# Instantaneous Newtonian component only. The ledger treats the 1PN work
# excess as a separate source. Never evolve the reconstructed profiles.
include("audit_surface_inputs.jl")
include("../docs/verification/late/balance.jl")
using Titan.Constants: M_SUN
using Titan.Gravity: halo_potential
using Titan.MeshMotion: graded_face
using LinearAlgebra

function audit_gravity(root,out,steps)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    bc,snapshot = audit_inputs(root)
    ispath(out) && error("Use a new output file")
    for step in steps
        s,cfg = snapshot(step)
        @assert cfg.hydro.gravity == :tov_1pn && !cfg.hydro.compatible_gravity_work
        p = argmax(s.T)
        # Locate the largest outward temperature rise within the peak.
        q = argmax(diff(log.(s.T[1:p])))
        @show step p s.T[1] s.T[p] s.m[p+1]/M_SUN q s.T[q] s.T[q+1] s.rho[q] s.rho[q+1]
        t = terms(s,bc;reconstruct=graded_face)
        @assert isapprox(sum(t.W),gravity_power(s,s,bc,1.0);rtol=1e-12)
        # With fixed radii and halo, the potential is quadratic in mass.
        # A symmetric difference is exact in real arithmetic. Limit the
        # perturbation to 10% in the most rapidly draining cell.
        h = 0.1 / maximum(abs.(diff(t.F)) ./ (s.rho .* t.V))
        function energy(dt)
            y = copy(s)
            y.rho .-= dt .* diff(t.F) ./ t.V
            y.m .-= dt .* t.F
            @assert minimum(y.rho) > 0
            energy_snapshot(y,cfg;ext_halo=bc.ext_halo).E_grav
        end
        derivative = (energy(h)-energy(-h))/(2h)
        @show h derivative sum(t.adv)+t.boundary
        @assert isapprox(derivative,sum(t.adv)+t.boundary;rtol=1e-6)
        for factor in (1,2,4,8), linear in (false,true)
            factor == 1 && linear && continue
            y = factor == 1 ? s : subdivide(s,factor,linear)
            a = factor == 1 ? t : terms(y,bc;reconstruct=graded_face)
            force = sum(a.W)
            transport = sum(a.adv)
            interior = transport + force
            j = argmax(abs.(a.adv .+ a.W)) + 1
            reconstruction = factor == 1 ? :original : linear ? :linear_volume : :constant
            Experiment.append_row(out,(;step,nz=y.nz,reconstruction,transport,force,
                interior,boundary=a.boundary,total=interior+a.boundary,
                ratio=interior/force,face=j,r_rsun=y.r[j]/R_SUN,
                peak_face_gap=a.adv[j-1]+a.W[j-1]))
        end
    end
end

audit_gravity(ARGS[1],ARGS[2],parse.(Int,ARGS[3:end]))
