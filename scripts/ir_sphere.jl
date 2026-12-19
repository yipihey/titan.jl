# Frozen medium. Solve Titan's assembled radiation rows for one backward
# Euler stage of duration R/c. The exact spatial transport problem for
# this time discretization includes 1/R in the extinction.
include("background_balance.jl")
using LinearAlgebra: SymTridiagonal, Tridiagonal, eigen, norm
import Titan.TimeRays as Rays

# At r=R/2 the distance to the upwind boundary in units of R is
# x = μ/2 + sqrt(3/4+μ²/4). Along that ray the excess blackbody
# energy in bath units is 3/4 + μs - s². Integrate analytically in s
# and use Gauss-Legendre quadrature over direction. The squared first
# eigenvector component already includes the angular factor 1/2.
function reference_flux(tau,order;core=0.)
    d = collect(1:order-1)
    q = eigen(SymTridiagonal(zeros(order),d./sqrt.(4 .* d.^2 .- 1)))
    a = 1+tau
    sum(eachindex(q.values)) do i
        μ = q.values[i]
        if core>0
            # Alternative source: uniform bright central sphere with
            # radius b=1/4. Integrate just the visible cone using the
            # half chord z inside it, μ_ray dμ_ray = z dz / r².
            b,r = 0.25,0.5
            z = b*(1+μ)/2
            x = sqrt(r^2-b^2+z^2)-z
            return q.vectors[1,i]^2*b*z/(2r^2)*core*tau/a*exp(-a*x)*(-expm1(-2a*z))
        end
        x = μ/2+sqrt(0.75+μ^2/4)
        b = exp(-a*x)
        m0 = -expm1(-a*x)/a
        m1 = (m0-x*b)/a
        m2 = (2m1-x^2*b)/a
        q.vectors[1,i]^2*μ*tau*(0.75m0+μ*m1-m2)
    end
end

# Offline alternative for one static stage, using the parent solver's
# K/J equation. Distribute the change in streaming in proportion to
# incident plus excess intensity. The independent variable is the face
# power difference. This does not replace history in a coupled solve.
function shape_control!(angular,grid,sink,E,r,a,flux)
    haskey(sink,:ir_shift) && error("Shape comparison needs the unsplit momentum solver")
    lab_c = 4π*E .* r.^2 .* vcat(0.,flux)
    shift = diff(sink[:ir_power_c] .- lab_c)./grid.volume .* (last(r)/a)
    raw = E .+ Rays.moments!(angular,grid)
    minimum(raw)>0 || error("Undefined directional distribution")
    i = 0
    for j in eachindex(grid.area), k in j:length(raw)
        i += 1
        for ray in (angular.inward,angular.outward)
            ray[i] += shift[k]*((E+ray[i])/raw[k])
        end
    end
end

function sphere(n,tau;tie_hi=RadiationConfig().flux_tie_hi,core=0.,shape=false,
                history=nothing,rate=1.)
    n>=4 && iseven(n) && tau>0 || throw(ArgumentError("Need a midpoint and positive depth"))
    (;st,cfg,bc,E,radius) = bath_state(n,tau,0.,false;transient_ir=true,tie_hi)
    x = st.r./radius
    grid = Rays.disk(st.r)
    dt = radius/C_LIGHT/rate
    if history !== nothing
        st.E .= history.E
        st.F .= history.F
        st.ir_history .= history.ir_history
    end
    old = build_old_stage(st,cfg)
    # Shell volume means of 1-(r/R)^2. Pure absorption and zero
    # velocity make the formal ray sources independent of F and E.
    source = 1 .- (3/5).*diff(x.^5)./diff(x.^3)
    if core>0
        n%4==0 || error("Need a face at R/4")
        source .= ifelse.(x[2:end].<=0.25,core,0.)
    end
    st.T .*= (1 .+ source).^0.25
    driving = tau.*source
    history === nothing || (driving .+= rate.*((st.E[1,:].-E)./E))
    L = EqLayout(cfg)
    sc = compute_scales(st,cfg;dt)
    delta = zeros((n+1)*L.neqn)
    R = similar(delta)
    # Eliminate the linear energy row analytically. Flux unknowns
    # exclude the reflecting centre. Scale interior rows by area.
    function rows(f,sink=nothing)
        power = vcat(0.,x[2:end].^2 .* f)
        st.E[1,:] .= E.*(1 .+ (driving .- 3 .* diff(power)./diff(x.^3))./(tau+rate))
        st.F[1,2:end] .= (C_LIGHT*E).*f
        residual!(R,delta,st,old,sc,cfg,bc,L,dt,1.;diag_out=sink)
        r = R[L.neqn+idx_F(L,1):L.neqn:end]
        r[1:end-1] ./= (4π*E).*st.r[2:end-1].^2
        r[end] /= C_LIGHT*E
        r
    end
    # Each row depends only on the flux and its two neighbours.
    # Use three colours for a centred numerical Jacobian. Steps
    # scale with shell width to keep the energy perturbation small.
    f = zeros(n)
    if core>0
        # Start the nonlinear iteration at the raw angular flux so
        # the first pressure denominator includes the escaping pulse.
        initial = Dict{Symbol,Any}()
        rows(f,initial)
        f .= initial[:ir_power_c][2:end]./(4π*E.*st.r[2:end].^2)
    end
    h = cbrt(eps())/n
    J = Tridiagonal(zeros(n-1),zeros(n),zeros(n-1))
    for _ in 1:10
        r = rows(f)
        norm(r,Inf)<1e-13 && break
        for c in 1:3
            d = zeros(n)
            d[c:3:n] .= h
            diff_r = (rows(f+d)-rows(f-d))/(2h)
            for j in c:3:n, i in max(1,j-1):min(n,j+1)
                J[i,j] = diff_r[i]
            end
        end
        f .-= J \ r
    end
    sink = Dict{Symbol,Any}()
    flux_row = norm(rows(f,sink),Inf)
    energy_row = norm(R[idx_E(L,1):L.neqn:n*L.neqn]./grid.volume.*(dt/E),Inf)
    st.ir_history .= sink[:ir_trial]
    angular = Rays.field(grid,st.ir_history)
    shape && shape_control!(angular,grid,sink,E,st.r,tau+rate,f)
    gap = maximum(abs,(st.E[1,:].-E).-Rays.moments!(angular,grid))/E
    min_I = 1+min(minimum(angular.inward),minimum(angular.outward))/E
    if shape
        KJ = Rays.factors!(zeros(n),Rays.geometry(st.r),angular,E)
        maximum(abs,KJ.-sink[:f_edd][1,:]) <= 2n*eps() || error("Directional shape changed")
    end
    flux = f[n÷2]
    if history !== nothing
        return st,(;flux,flux_row,energy_row,gap,min_I)
    end
    rate==1 || error("The single-step reference requires R/c")
    reference = reference_flux(tau,64;core)
    quad = abs(reference-reference_flux(tau,32;core))
    (;n,tau,depth=tau/n,flux,reference,rel=flux/reference-1,quad,flux_row,energy_row,gap,min_I)
end

function report_sphere(mode="default")
    if mode in ("core","shape")
        header = true
        for n in (8,16,32,64,128), tau in (0.08,4.,16.), core in (1.,100.), tie in (1.,0.)
            row = (;core,tie,sphere(n,tau;tie_hi=tie,core,shape=mode=="shape")...)
            header && println(join(keys(row),','))
            header = false
            println(join(values(row),','))
            flush(stdout)
        end
        return
    end
    mode in ("default","moment","refine") || error("Expected default, moment, refine, core or shape")
    depths = mode=="refine" ? (32.,64.) : (0.08,4.,8.,16.,32.,64.,512.)
    sizes = mode=="refine" ? (256,512) : (8,16,32,64,128)
    header = true
    for n in sizes, tau in depths
        row = mode=="moment" ? sphere(n,tau;tie_hi=0.) : sphere(n,tau)
        header && println(join(keys(row),','))
        header = false
        println(join(values(row),','))
        flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && report_sphere(ARGS...)
