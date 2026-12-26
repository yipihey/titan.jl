# Instantaneous Eulerian gravitational energy balance, independent of dt.
include(joinpath(@__DIR__,"../../../scripts/refine.jl"))
using Titan.MeshMotion: face_area, vanleer_face, vanleer_slope
using Titan.Constants: G_NEWTON, R_SUN

# Keep the historical reconstruction for the archived December 12 report.
# Later solver revisions use graded_face for material fluxes.
function transport_inputs(st,bc; reconstruct=vanleer_face)
    r,u,m,d,n = st.r,st.u,st.m,st.rho,st.nz
    rc = (r[1:end-1] .+ r[2:end])./2
    V = [zone_volume(r[k],r[k+1],true) for k in 1:n]
    dm = d .* V
    M = 0.5 .* ([0.0;dm] .+ [dm;0.0])
    F = zeros(n+1)
    for j in 2:n
        F[j] = face_area(r[j],true)*u[j]*reconstruct(d,r,rc,u[j],j,n)
    end
    F[end] = face_area(r[end],true)*u[end]*(u[end]<0 ? bc.rho_outer : d[end])
    (;r,u,m,n,V,dm,M,F)
end

function terms(st,bc; reconstruct=vanleer_face)
    (;r,u,m,n,V,M,F) = transport_inputs(st,bc;reconstruct)
    # U = sum_j M_j phi_j with m_j the sum of the masses interior to j.
    # dU/d(dm_k) includes both nodal weights and all exterior m_j.
    coeff = [j==1 ? 0.0 : -G_NEWTON/r[j] for j in 1:n+1]
    phi = coeff .* m .+ halo_potential.(Ref(bc.ext_halo),r)
    gradient = [(phi[k]+phi[k+1])/2 + sum(M[j]*coeff[j] for j in k+1:n+1) for k in 1:n]
    adv = diff(gradient) .* F[2:n]
    boundary = -gradient[end]*F[end]
    W = [-M[j]*u[j]*grav_accel(r[j],m[j]+halo_mass(bc.ext_halo,r[j]),
                                0.0,0.0,0.0,:newtonian,true) for j in 2:n]
    (;r,n,V,F,adv,boundary,W)
end

# Reconstruct only the mass and velocity for a spatial sensitivity test.
# Each original shell retains its mass. No evolved state is created.
function subdivide(st,factor,linear)
    v = st.r.^3
    centers = (v[2:end] .+ v[1:end-1])./2
    r = [st.r[1]]
    u = [st.u[1]]
    rho = Float64[]
    m = [st.m[1]]
    for k in 1:st.nz
        slope = linear ? vanleer_slope(st.rho,centers,k,st.nz) : 0.0
        limit = 2*st.rho[k]/(v[k+1]-v[k])
        slope = clamp(slope,-limit,limit)
        for i in 1:factor
            f = i/factor
            push!(r,i==factor ? st.r[k+1] : (1-f)*st.r[k]+f*st.r[k+1])
            push!(u,(1-f)*st.u[k]+f*st.u[k+1])
            density = st.rho[k] + slope*((r[end]^3+r[end-1]^3)/2-centers[k])
            push!(rho,density)
            push!(m,m[end]+density*zone_volume(r[end-1],r[end],true))
        end
        @assert isapprox(m[end],st.m[k+1];rtol=1e-8)
    end
    @assert minimum(rho)>0
    (;r,u,m,rho,nz=length(rho))
end

function balance(out,table)
    ispath(table) && error("Give a new table file")
    ispath(out) && error("Give a new output file")
    (;st,cfg,bc) = Experiment.reference("massive",-1.0)
    @assert cfg.mesh.mode == :eulerian && cfg.mesh.geometry == :spherical
    @assert cfg.hydro.gravity == :newtonian && !cfg.hydro.hydrostatic
    @assert bc.outer_kind == :inflow && bc.ext_halo !== nothing
    (;r,n,V,F,adv,boundary,W) = terms(st,bc)
    # Confirm the derivative independently by advancing the mass equation
    # forward and backward. U is quadratic in mass at fixed radius.
    function potential(dt)
        y = copy(st)
        y.rho .-= dt .* diff(F) ./ V
        y.m .-= dt .* F
        @assert minimum(y.rho)>0
        energy_snapshot(y,cfg;ext_halo=bc.ext_halo).E_grav
    end
    dt = 1.0e5
    slope = (potential(dt)-potential(-dt))/(2dt)
    @assert isapprox(sum(adv)+boundary,slope;rtol=1e-6)
    @assert isapprox(sum(W),gravity_power(st,st,bc,1.0);rtol=1e-12)
    @show slope sum(adv) boundary sum(W) (sum(adv)+boundary+sum(W))
    for linear in (false,true), factor in (1,2,4,8,16)
        sample = factor == 1 ? st : subdivide(st,factor,linear)
        t = terms(sample,bc)
        gap = sum(t.adv)+t.boundary+sum(t.W)
        Experiment.append_row(table,(;reconstruction=linear ? :linear_volume : :constant,
            nz=sample.nz,transport=sum(t.adv),boundary=t.boundary,force=sum(t.W),
            gap_erg_s=gap,fraction=gap/sum(t.W)))
    end
    for j in 2:n
        Experiment.append_row(out,(;face=j,r_rsun=r[j]/R_SUN,flux_g_s=F[j],
            potential_rate=adv[j-1],gravity_power=W[j-1],gap_erg_s=adv[j-1]+W[j-1]))
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    balance(ARGS...)
end
