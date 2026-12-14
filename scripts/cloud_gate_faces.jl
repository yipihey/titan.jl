# Evaluate the part of the radiation energy row due to the change
# from piecewise-constant upwind to the limited face reconstruction.
# No alteration of the residual used by D1.
include("cloud_gate_differences.jl")
import Titan.Residuals as Res

function correction(w,cfg,j)
    r,rc = w.rθ,w.rcθ
    n = length(rc)
    E = view(w.Eθ,1,:)
    function increment(speed)
        donor = ForwardDiff.value(speed)>=0 ? j-1 : j
        Res._radiation_face_energy(E,r,rc,speed,j,n)-E[donor]
    end
    depth(k) = w.dθ[k]*w.chi_m[1,k]*(r[k+1]-r[k])
    weight = Res.flux_tie_weight((depth(j-1)+depth(j))/2,
        cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi)
    p = Res._thin_work_pressure(w.f_edd[1,j-1],w.f_edd[1,j],rc[j-1],r[j],rc[j],
                                increment(w.uθ[j]))
    a = cfg.mesh.mode==:lagrangian ? zero(p) : w.ur[j]*increment(w.ur[j])
    w.Aθ[j]*(a+weight*w.uθ[j]*p)
end

function inspect_faces(io,st,cfg,bc,k,phase)
    L = EqLayout(cfg)
    n = L.neqn*(st.nz+1)
    v = [0.7*sin(1.3*i+0.5+phase)+0.3*cos(0.7*i+phase) for i in 1:n]
    v[L.iu] = 0.
    v ./= norm(v)
    old,sc = build_old_stage(st,cfg),compute_scales(st,cfg)
    function values_at(h)
        d = v.*h
        R = similar(d)
        residual!(R,d,st,old,sc,cfg,bc,L,st.dt_next,1.)
        w = Res._resid_ws(eltype(d),st.nz,L.ng,L.ns,st.nnuc)
        (R[(k-1)*L.neqn+idx_E(L,1)],correction(w,cfg,k+1)-correction(w,cfg,k))
    end
    ad = map(x->ForwardDiff.partials(x)[1],values_at(ForwardDiff.Dual(0.,1.)))
    for h in (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)
        fd = (values_at(h) .- values_at(-h)) ./ (2h)
        diff = ad .- fd
        println(io,join((k,phase,h,ad...,fd...,diff...,(diff[1]-diff[2])/abs(ad[1])),','))
    end
end

function face_probe(path)
    ispath(path) && error("Need new output")
    st,cfg,bc = _state_abn02(nz=100,nsteps=2)
    open(path,"w") do io
        println(io,"node,phase,h,ad,ad_face,fd,fd_face,gap,gap_face,remainder")
        for (k,phase) in ((62,0.),(79,pi/2))
            inspect_faces(io,st,cfg,bc,k,phase)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && face_probe(only(ARGS))
