# Linear, static grey pulse. Backward Euler on the existing untied
# momentum rows. Independently evaluate every assembled radiation residual.
include("cloud_ir_pulse.jl")
using LinearAlgebra: Tridiagonal, factorize

function pulse_momentum(n,τ,steps)
    (;st,cfg,bc,E,radius) = bath_state(n,τ,0.,false;tie_hi=0.)
    pulse!(st)
    L = EqLayout(cfg)
    dt = radius/(C_LIGHT*steps)
    δ = zeros(L.neqn*(n+1))
    R = similar(δ)
    # Dimensionless excess x = E/Ebath-1, q = F/(c Ebath).
    # Constant absorption, constant source and isotropic angular factors.
    # Eliminate q_new = q_old/a - b*(x_right-x_left) on interior faces.
    V = [zone_volume(st.r[k],st.r[k+1],true) for k in 1:n]
    A = 4π .* st.r.^2
    a = 1+τ/steps
    b = [C_LIGHT*dt*A[j]/(3a*(V[j-1]+V[j])/2) for j in 2:n]
    d = fill(a,n)
    hi,lo = zeros(n-1),zeros(n-1)
    for k in 1:n-1
        g = C_LIGHT*dt*A[k+1]*b[k]
        hi[k] = -g/V[k]
        lo[k] = -g/V[k+1]
        d[k] -= hi[k]
        d[k+1] -= lo[k]
    end
    d[n] += C_LIGHT*dt*A[end]/(2V[n])
    solver = factorize(Tridiagonal(lo,d,hi))
    x = vec(st.E)./E .- 1
    q = zeros(n+1)
    energy = flux = 0.
    half = NaN
    for i in 1:steps
        old = build_old_stage(st,cfg)
        q ./= a
        q[end] = 0. # surface contribution is in d[n]
        x = solver \ (x .- (dt*C_LIGHT).*diff(A.*q)./V)
        q[2:n] .-= b .* diff(x)
        q[end] = x[end]/2
        st.E[1,:] .= E .* (1 .+ x)
        st.F[1,:] .= C_LIGHT*E .* q
        residual!(R,δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
        energy,flux = pulse_defects(R,L,st,E,dt,energy,flux)
        i==steps÷2 && (half=x[1])
    end
    (;n,τ,steps,half,full=x[1],energy,flux)
end

function momentum_report()
    println("n,tau,steps,half,full,energy,flux")
    for n in (16,32,64,128), steps in (n,4n)
        println(join(values(pulse_momentum(n,1e-7,steps)),','))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && momentum_report()
