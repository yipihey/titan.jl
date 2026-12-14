# Independent finite differences for the D1 ionization front. Run with
# --project=SOLVER. No solver methods or trial states are modified.
include("front_thermal.jl")

# Only these variables use P(d) or simplex weights constructed from P(d).
function positive_indices(L,nz)
    eqs = [Titan.Residuals.idx_E.(Ref(L),1:L.ng); L.ix0 .+ (1:L.ns+L.ny)]
    [i+(k-1)*L.neqn for k in 1:nz for i in eqs]
end

function coordinates(x,curve)
    curve == :native && return x
    # P(-x) = 1/P(x). Both target ratios have the same symmetry.
    t = abs(x)
    z = if curve == :exponential
        expm1(t)
    elseif curve == :rational
        t < 2 || error("Outside reciprocal map")
        t/(1-t/2)
    else
        error("Unknown curve")
    end
    copysign(NewtonKrylov._posmap_inv_increment(z),x)
end

function probe_front(io,st,cfg,bc,phase)
    c=_fd5_check(st,cfg,bc,1e3,1.;phase)
    L=c.L
    old=build_old_stage(st,cfg)
    sc=compute_scales(st,cfg)
    indices=positive_indices(L,st.nz)
    # Prediction for the h^3 error, independent of the FD calculations.
    q=zeros(length(c.v))
    q[indices] .= c.v[indices].*abs.(c.v[indices]).^3
    pred=similar(q)
    jv_ad!(pred,q,st,old,sc,cfg,bc,L,1e3,1.)
    @assert all(isfinite,pred) && all(isfinite,c.Jv)
    function evaluate(t,curve)
        d=c.v.*t
        for i in indices
            d[i]=coordinates(d[i],curve)
        end
        R=similar(d)
        residual!(R,d,st,old,sc,cfg,bc,L,1e3,1.)
        @assert all(isfinite,R)
        R
    end
    for curve in (:native,:exponential,:rational)
        @assert evaluate(0.,curve) == c.R0
        for h in (0.16,0.08,0.04,0.02,SPACINGS...)
            diff=[evaluate(m*h,curve).-evaluate(-m*h,curve) for m in 1:4]
            for i in L.it:L.neqn:length(c.v)
                x,y,z,w=(diff[j][i] for j in 1:4)
                fd5=(8x-y)/(12h)
                fd7=(45x-9y+z)/(60h)
                fd9=(672x-168y+32z-3w)/(840h)
                if curve==:native && h in SPACINGS
                    @assert fd5==c.fd[i,findfirst(==(h),SPACINGS)]
                end
                scale=max(1e-10*c.per_eq_scale[L.it],1e-30)
                println(io,join((Int(cfg.convection.enabled),phase,curve,h,cld(i,L.neqn),
                    scale,c.R0[i],c.Jv[i],pred[i],fd5,fd7,fd9),','))
            end
        end
        flush(io)
    end
end

function front_tangents(path,st,cfg,bc)
    ispath(path) && error("Use a new output file")
    open(path,"w") do io
        println(io,"tdc,phase,curve,h,node,scale,base,ad,quartic,fd5,fd7,fd9")
        for on in (false,true), phase in (0.,π/2,π/4,-π/4)
            probe_front(io,st,_with(cfg;convection=_with(cfg.convection;enabled=on)),bc,phase)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    front_tangents(only(ARGS),_state_ionfront(nz=100)...)
end
