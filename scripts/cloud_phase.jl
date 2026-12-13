# A pressure-forced parcel. Solve the energy and rate equations together
# with a unit log pressure perturbation, independently of Titan's elimination.
include("cloud_adiabat.jl")
using Titan.Constants: A_RAD

function forced_parcel(d,ω; radiation=true)
    ρ,T,p = BigFloat.((d.ρ,d.T,d.p))
    pr = radiation ? BigFloat(A_RAD)*T^4/3 : zero(p)
    P = p + pr
    n = length(d.dp)
    size(d.dS)==(n-2,n) && length(d.du)==n || error("Bad parcel dimensions")
    # Unknowns are dlnρ, dlnT and the absolute species perturbations.
    # The energy equation is de = P dρ/ρ² including aT⁴/ρ in e.
    M = zeros(Complex{BigFloat},n,n)
    M[1,:] .= d.dp ./ P
    M[2,:] .= d.du .* (ρ/P)
    M[3:end,:] .= -d.dS
    M[:,1] .*= ρ
    M[:,2] .*= T
    M[1,2] += 4pr/P
    M[2,1] -= 1+3pr/P
    M[2,2] += 12pr/P
    for j in 3:n
        M[j,j] += im*BigFloat(ω)
    end
    rhs = zeros(eltype(M),n)
    rhs[1] = 1
    x = M \ rhs
    denom = abs.(M)*abs.(x) + abs.(rhs)
    err = maximum(map((e,a) -> iszero(a) ? abs(e) : abs(e)/a, M*x-rhs,denom))
    (;compliance=ComplexF64(x[1]),nad=ComplexF64(x[2]),backward=Float64(err))
end

function phase_sample(st,cfg,bc,L)
    ws = gas_endpoint(st,cfg,bc,L,2).w
    p = [parcel(ws,k,cfg,bc.ext_halo,L.ng,L.ns) for k in 1:2]
    f = [forced_parcel(x.d,x.ω) for x in p]
    gamma = [inv(x.compliance) for x in f]
    avg = (gamma[1]+gamma[2])/2
    # Retain the face averaging order. Only change the order of real
    # projection and inversion. Leave the loss, cp and delta untouched.
    χ = real(inv(avg))
    j = 2
    mean(x) = (x[1]+x[2])/2
    H = ws.ell_if[j]/cfg.convection.alpha_mlt
    back = hasproperty(ws,:Pambient_z) ? ws.Pambient_z : ws.Ptot_z
    jump = log(back[2]/back[1])
    denom = mean(ws.del_z)*(ws.rcθ[2]-ws.rcθ[1])/H
    sup(response) = (log(st.rho[2]/st.rho[1])-jump*response)/denom
    flux(s) = tdc_flux(st.w[j],ws.a_if[j],ws.U_if[j],s,ws.ell_if[j],
                       mean(st.rho),mean(ws.cp_z),mean(st.T),H,_tdc_par(cfg))
    # The production formula uses the arithmetic mean of the real parts.
    raw = mean(ws.gam1_z)
    scale = maximum(abs,gamma)
    gamma_error = maximum(abs(real(gamma[k])-p[k].full.gam1) for k in 1:2)/scale
    nad_error = maximum(abs(real(f[k].nad)-p[k].full.nad) for k in 1:2)
    row = (;step=st.step,T2_K=st.T[2],omega=p[2].ω,real1=real(gamma[1]),imag1=imag(gamma[1]),
           real2=real(gamma[2]),imag2=imag(gamma[2]),mean_real=raw,mean_imag=imag(avg),
           inverse_real=inv(raw),real_inverse=χ,flux=ws.F_conv[j],
           reconstructed=flux(sup(inv(raw))),pressure_flux=flux(sup(χ)),
           gamma_error,nad_error,backward=maximum(x.backward for x in f))
    all(isfinite,values(row)) || error("Nonfinite pressure response")
    row
end

function phase_history(root,manifest,out)
    trial_replay(root,manifest,out,310,377,2) do st,cfg,bc,L,sink
        row = phase_sample(st,cfg,bc,L)
        row.flux == sink[:F_conv][2] || error("Inconsistent endpoint")
        Experiment.append_row(joinpath(out,"history.csv"),row)
        st.step==373 || return
        trial = deepcopy(st)
        function sample(t)
            trial.T[2] = t
            phase_sample(trial,cfg,bc,L)
        end
        # Span the two neighboring accepted shell temperatures at 372 and 374.
        # These are conditional probes of step 373, not interpolated states.
        prior = nothing
        for t in 300.:1.:426.
            cur = sample(t)
            Experiment.append_row(joinpath(out,"scan.csv"),cur)
            if !isnothing(prior) && signbit(prior.mean_real)!=signbit(cur.mean_real)
                a,b = prior,cur
                for i in 1:20
                    mid = sample((a.T2_K+b.T2_K)/2)
                    if signbit(mid.mean_real)==signbit(a.mean_real)
                        a=mid
                    else
                        b=mid
                    end
                    for v in (a,b)
                        Experiment.append_row(joinpath(out,"brackets.csv"),(;iteration=i,v...))
                    end
                end
            end
            prior = cur
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==3 || error("Expected RUN MANIFEST NEW_OUT")
    phase_history(ARGS...)
end
