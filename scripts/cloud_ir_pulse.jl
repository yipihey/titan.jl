# Manufactured initial radiation momentum response in a static sphere.
# Never modify a cloud checkpoint or solve the gas equations.
include("background_balance.jl")

function pulse!(s)
    for k in 1:s.nz
        x = (s.r[k]+s.r[k+1]) / s.r[end] # twice the midpoint radius / R
        s.E[1,k] *= 1 + max(1-x^2,0.)^2
    end
end

function pulse_sample(n,τ)
    n>=8 && n%4==0 || error("Need a face at R/4")
    j = 1+n÷4
    function response(tie_hi)
        (;R,L,st,E,radius) = radiation_rows(n,τ,0.,false;initialize! = pulse!,tie_hi)
        # Zero trial flux and no velocity. The only driving term in
        # the ordinary momentum equation is the pressure gradient.
        area = 4π*st.r[j]^2
        row = R[(j-1)*L.neqn+idx_F(L,1)]
        raw = -row/(area*E/n)
        # The time term multiplies dF/dt by the dual volume / c².
        dual = zone_volume(st.r[j-1],st.r[j+1],true)/2
        scaled = -row*radius/(dual*E)
        (;raw,scaled)
    end
    default = response(RadiationConfig().flux_tie_hi)
    momentum = response(0.)
    # At R/4 the analytic pressure derivative is -E_bath/R.
    # With the flux constrained, raw measures the requested F/c
    # in units of E_bath/n, not a time derivative.
    (;n,τ,tied_flux=default.raw,momentum=momentum.scaled,analytic=1.)
end

# Dimensionless maxima over all grey radiation rows, including the origin
# and surface. Use the same normalizations for both formulations.
function pulse_defects(R,L,st,E,dt,energy,flux)
    n = st.nz
    for k in 1:n
        v = zone_volume(st.r[k],st.r[k+1],true)
        energy = max(energy,abs(R[(k-1)*L.neqn+idx_E(L,1)])*dt/(E*v))
    end
    for j in 1:n+1
        scale = j in (1,n+1) ? C_LIGHT*E : 4π*st.r[j]^2*E
        flux = max(flux,abs(R[(j-1)*L.neqn+idx_F(L,1)])/scale)
    end
    energy,flux
end

# A frozen gas reservoir at the bath temperature absorbs the excess.
# With no response from the constrained flux the discrete energy solution
# is local backward-Euler absorption. Check that candidate in every
# assembled radiation row, including both boundaries.
function pulse_decay(n,τ,steps)
    (;st,cfg,bc,E,radius) = bath_state(n,τ,0.,false)
    pulse!(st)
    L = EqLayout(cfg)
    dt = radius/(C_LIGHT*steps)
    δ = zeros(L.neqn*(n+1))
    R = similar(δ)
    initial = st.E[1,1]-E
    energy = flux = 0.
    for _ in 1:steps
        old = build_old_stage(st,cfg)
        st.E .= E .+ (st.E .- E)./(1+τ/steps)
        residual!(R,δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
        energy,flux = pulse_defects(R,L,st,E,dt,energy,flux)
    end
    # At ct=R all characteristics reaching the entire first cell came
    # from outside the perturbed half-radius, so its exact excess is zero.
    (;n,τ,steps,retained=(st.E[1,1]-E)/initial,exact=0.,energy,flux)
end

function decay_report()
    println("n,tau,steps,retained,exact,energy,flux")
    for τ in (1e-4,1e-7,1e-10), n in (8,32,128), steps in (1,8,64)
        println(join(values(pulse_decay(n,τ,steps)),','))
    end
end

function pulse_report()
    println("n,tau,tied_flux,momentum,analytic")
    for τ in (1e-4,1e-7,1e-10), n in (8,16,32,64,128)
        println(join(values(pulse_sample(n,τ)),','))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && pulse_report()
