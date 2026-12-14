# Recover the effect of rounding the chemical trial state independently
# of the production AD product. Run with --project=<solver checkout>.
include("front_thermal.jl")

# For x,y and neutral z, the two log odds are log(x/z) and log(y/z).
# Their differentials undo the normalization. Divide by d log(weight)/dt
# to convert the rounding displacement to the original Newton coordinates.
function log_slope(t)
    u = abs(t)
    (1+u/(1+u)^3) / (1+u+(u/(1+u))^2/2)
end

function roundoff(st,L,d,x)
    delta=zeros(length(d))
    @assert L.ns==6
    for j in 1:st.nz, k in (1,3,5)
        i = (j-1)*L.neqn + L.ix0 + k
        a,b = reference(st.x_chem[k,j],st.x_chem[k+1,j],d[i],d[i+1])
        z = 1-a-b
        da,db = x[k,j]-a,x[k+1,j]-b
        @assert min(z,a,b)>0 && abs(da+db)<z
        delta[i] = Float64(da/a+(da+db)/z)/log_slope(d[i])
        delta[i+1] = Float64(db/b+(da+db)/z)/log_slope(d[i+1])
    end
    delta
end

function probe(io,st,cfg,bc,phase)
    c=_fd5_check(st,cfg,bc,1e3,1.;phase)
    L=c.L
    sc=compute_scales(st,cfg); old=build_old_stage(st,cfg)
    function evaluate(d)
        R = similar(d)
        residual!(R,d,st,old,sc,cfg,bc,L,1.e3,1.)
        @assert all(isfinite,R)
        R
    end
    # Compare a range of powers of two. No AD slopes enter the correction.
    factors=(2.0^12,2.0^18,2.0^24)
    function point(t)
        d=t.*c.v
        R=evaluate(d)
        w=Titan.Residuals._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        delta=roundoff(st,L,d,w.xn)
        C=[(evaluate(d.+m.*delta).-evaluate(d.-m.*delta))./(2m) for m in factors]
        R,C,maximum(abs,delta)
    end
    for (k,h) in enumerate(SPACINGS)
        points = map(point,(h,-h,2h,-2h))
        fd(a,b,c,d) = (8*(a-b)-(c-d))/(12h)
        raw=fd(first.(points)...)
        @assert raw==c.fd[:,k]
        extent=maximum(last,points)
        for (l,m) in enumerate(factors)
            correction=fd((p[2][l] for p in points)...)
            slope=raw-correction
            for eq in 1:L.neqn
                rows=eq:L.neqn:length(raw)
                scale=c.per_eq_scale[eq]*1e-10
                for (j,i) in enumerate(rows)
                    denom=max(abs(raw[i]),abs(c.Jv[i]),scale,1e-30)
                    error=(slope[i]-c.Jv[i])/denom
                    println(io,join((Int(cfg.convection.enabled),phase,eq,j,h,Int(m),extent,
                                     c.Jv[i],raw[i],correction[i],denom,c.errs[i,k],error),','))
                end
            end
        end
        println("convection=",cfg.convection.enabled," phase=",phase," h=",h," max amplified correction=",last(factors)*extent)
        flush(stdout)
    end
end

function run_front(path)
    st,c,bc=_state_ionfront(nz=100)
    ispath(path) && error("Use a new file")
    setprecision(BigFloat,256) do
        open(path,"w") do io
            println(io,"tdc,phase,eq,node,h,factor,max_delta,ad,fd,roundoff,scale,raw,corrected")
            for cfg in (_with(c;convection=_with(c.convection;enabled=false)),c), phase in (0.,π/2)
                probe(io,st,cfg,bc,phase)
                flush(io)
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run_front(only(ARGS))
