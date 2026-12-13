# Compare production Jacobian products with finite differences at the
# exact D1 states. Run in its own process with --project=SOLVER.
# Load the archived test inputs and no test suite, as in cloud_restart_probe.
withenv("TITAN_GATES_ONLY"=>"probe") do
    include(joinpath(dirname(Base.active_project()),"test","test_production_gates.jl"))
end
using Titan.Residuals: _resid_ws, _thin_work_pressure, _radiation_face_energy, _thin_flux_over_c, flux_tie_weight

# Isolate the pressure work from reconstructed face energy (first group)
# and the angular term of the optically thin flux constraint (groups 2,4).
# Read scratch arrays immediately after the unmodified residual call.
function components(st,cfg,bc,dt,v,old,sc,L,x,ad)
    D = ForwardDiff.Dual{ForwardDiff.Tag{NewtonKrylov._NKJvTag,Float64},Float64,1}
    d = ad ? [D(x*u,ForwardDiff.Partials((u,))) for u in v] : v.*x
    R = similar(d)
    residual!(R,d,st,old,sc,cfg,bc,L,dt,1.;lresp_mode=ad ? 2 : 0)
    w = _resid_ws(eltype(d),st.nz,L.ng,L.ns,st.nnuc)
    term = zeros(eltype(d),length(R))
    reconstruction = similar(term)
    fill!(reconstruction,zero(eltype(d)))
    weight = fill(NaN,length(R))  # boundary rows have no interior tie weight
    for g in (1,2,4)
        for j=2:st.nz
            r,u,E,f = w.rθ,w.uθ,w.Eθ,w.f_edd
            tau = (w.dθ[j-1]*w.chi_m[g,j-1]*(r[j]-r[j-1])+w.dθ[j]*w.chi_m[g,j]*(r[j+1]-r[j]))/2
            a = flux_tie_weight(tau,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi)
            # Diagnostic only. Preserve the actual velocity and angular
            # factors. Isolate departures from a smooth face average.
            mean_energy = (E[g,j-1]+E[g,j])/2
            if g==1
                e = _radiation_face_energy(view(E,1,:),r,w.rcθ,u[j],j,st.nz)
                p = _thin_work_pressure(f[g,j-1],f[g,j],w.rcθ[j-1],r[j],w.rcθ[j],e)
                power = w.Aθ[j]*u[j]*(a*p)
                i = (j-1)*L.neqn+idx_E(L,g)
                term[i-L.neqn] += power
                term[i] -= power
                difference = _thin_work_pressure(f[g,j-1],f[g,j],w.rcθ[j-1],r[j],w.rcθ[j],e-mean_energy)
                extra = w.Aθ[j]*u[j]*(a*difference)
                reconstruction[i-L.neqn] += extra
                reconstruction[i] -= extra
                weight[i] = ForwardDiff.value(a)
            else
                i = (j-1)*L.neqn+idx_F(L,g)
                term[i] = -w.Aθ[j]*a*_thin_flux_over_c(w.h_edd[g,j],E[g,j-1],E[g,j])
                reconstruction[i] = -w.Aθ[j]*a*_thin_flux_over_c(w.h_edd[g,j],
                    E[g,j-1]-mean_energy,E[g,j]-mean_energy)
                weight[i] = ForwardDiff.value(a)
            end
        end
    end
    if ad
        return (ForwardDiff.partials.(R,1),ForwardDiff.partials.(term,1),
                ForwardDiff.partials.(reconstruction,1),weight)
    end
    return R,term,reconstruction,weight
end

function direction(n,phase;fixed=nothing)
    v=[0.7*sin(1.3*i+0.5+phase)+0.3*cos(0.7*i+phase) for i=1:n]
    isnothing(fixed) || (v[fixed]=0.)
    v ./ norm(v)
end

function scan(io,st,cfg,bc,phase)
    L=EqLayout(cfg)
    v=direction((st.nz+1)*L.neqn,phase;fixed=L.iu)
    sc=compute_scales(st,cfg);old=build_old_stage(st,cfg)
    evalat(x,ad) = components(st,cfg,bc,st.dt_next,v,old,sc,L,x,ad)
    J,P,U,weights=evalat(0.,true)
    original=similar(J)
    jv_ad!(original,v,st,old,sc,cfg,bc,L,st.dt_next,1.)
    @assert isequal(original,J)
    for h in (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)
        A,p,u,_=evalat(h,false); B,q,vface,_=evalat(-h,false)
        # Approximate the mean slope over [-h,h] by its midpoint on each half.
        # A switch at zero can affect the central product while the secant
        # still agrees with this independent integral of the two slopes.
        C=first(evalat(h/2,true)); D=first(evalat(-h/2,true))
        for eq in (idx_E(L,1),idx_F(L,2),idx_F(L,4))
            scale=maximum(abs,@view J[eq:L.neqn:end])
            for k=1:st.nz+1
                i=(k-1)*L.neqn+eq
                fd=(A[i]-B[i])/(2h); comp=(p[i]-q[i])/(2h)
                avg=(C[i]+D[i])/2
                denom=max(abs(fd),abs(J[i]),1e-10*scale,1e-30)
                raw=fd-J[i]
                smooth=raw-((u[i]-vface[i])/(2h)-U[i])
                println(io,join((phase,eq,k,h,weights[i],J[i],fd,P[i],comp,avg,
                                 raw/denom,(raw-(comp-P[i]))/denom,(fd-avg)/denom,smooth/denom),','))
            end
        end
        flush(io)
    end
end

function front(io,st,cfg,bc,phase)
    L=EqLayout(cfg); n=(st.nz+1)*L.neqn
    v=direction(n,phase)
    sc=compute_scales(st,cfg);old=build_old_stage(st,cfg)
    J=zeros(n)
    jv_ad!(J,v,st,old,sc,cfg,bc,L,1.e3,1.)
    scale=maximum(abs,@view J[L.it:L.neqn:end])
    # Odd polynomial differentiation. Cancel cubic, quintic and seventh-order terms.
    coeff = [Float64(j/8)^m for m in (1,3,5,7), j in 1:8] \ [1.,0.,0.,0.]
    for h in (0.03,0.01,0.003,0.001,0.0003,0.0001,3e-5)
        R = [zeros(n) for j=1:8]
        buf = zeros(n)
        for j=1:8
            residual!(R[j],(j*h).*v,st,old,sc,cfg,bc,L,1.e3,1.)
            residual!(buf,(-j*h).*v,st,old,sc,cfg,bc,L,1.e3,1.)
            R[j] .-= buf
        end
        for k=1:st.nz+1
            i=(k-1)*L.neqn+L.it
            fd5=(8R[1][i]-R[2][i])/(12h)
            smooth=sum(coeff[j]*R[j][i] for j in 1:8)/(16h)
            err(x)=abs(x-J[i])/max(abs(x),abs(J[i]),1e-10*scale,1e-30)
            println(io,join((phase,k,h,J[i],fd5,smooth,err(fd5),err(smooth)),','))
        end
        flush(io)
    end
end

dir=mkdir(only(ARGS))
sa,ca,ba=_state_abn02(nz=100,nsteps=2)
si,ci,bi=_state_ionfront(nz=100)
cn=_with(ci;convection=_with(ci.convection;enabled=false))
open(joinpath(dir,"components.csv"),"w") do io
    println(io,"phase,eq,node,h,weight,ad,fd,term_ad,term_fd,midpoints,raw,rest,integral,smooth_face")
    for phase in (0.,π/2)
        scan(io,sa,ca,ba,phase)
    end
end
open(joinpath(dir,"stencil.csv"),"w") do io
    println(io,"phase,node,h,ad,fd5,polynomial,error5,error8")
    for phase in (0.,π/2)
        front(io,si,cn,bi,phase)
    end
end
