# Offline path reconstruction shared by the prescribed and coupled tests.
using ForwardDiff: value

# w = integral exp(-t*u) du, v = integral (1-exp(-t*u))/t du
# on u in [0,1]. Return 1-w separately to resolve small optical depths.
# v(t) = sum (-t)^n/(n+2)!. At the solver's split of 1/2, the first
# omitted value and derivative terms are below 9e-20 and 3e-18.
const RAMP = ntuple(i->1/factorial(i+1),16)
@inline function ray_weights(t)
    if value(t)<0.5
        # Differentiating (t*v)/t cancels the leading slope at small t.
        v = evalpoly(-t,RAMP)
        return one(t)-t*v,v,t*v
    end
    w = (one(t)-exp(-t))/t
    w,(one(t)-w)/t,one(t)-w
end

# Recover a nonnegative old profile with the given mean, using as
# much of the local stationary emission as that mean can support.
# Total intensity = bath + deviation. x=χL, y=L/(cΔt), Q=qL.
function segment_update(I,old,lo,Q,x,y,bath)
    a = x+y
    w,v,_ = ray_weights(x)
    _,_,by = ray_weights(y)
    wa,va,_ = ray_weights(a)
    e = exp(-x)
    d = old-v*Q
    absorbed = -expm1(-a)
    # Both forms equal w(x)-exp(-x). Use the same small-depth
    # split as the underlying ramp integral to avoid cancellation.
    slope = x < 0.5 ? x*(w-v) : w-e
    b = slope+e*by
    if d+w*bath >= 0
        # Old profile = stationary source + inferred incoming mode.
        # y*g = exp(-x)*(1-exp(-y))/w, g = exp(-x)*w(y)/w.
        yg = e*(-expm1(-y))/w
        source = w*Q+yg*d
        retained = (y/a)*(b/w)
        # Keep small changes to long-lived means in the second word.
        if retained>0.5
            change = wa*I-((x+yg)/a)*d
            mean,tail = Rays._store(old,change+retained*lo)
        else
            mean,tail = Rays._store(wa*I+v*Q+retained*d,retained*lo)
        end
    else
        # No old incident mode. The old emissivity was limited by the
        # available mean. Evaluate as positive terms for a dark start.
        m = old+bath
        q = Q+x*bath
        source = wa*q + (y/a)*b*m/v - absorbed*bath
        mean,tail = Rays._store(old,wa*(I+bath)+(q-m/v)*va+(1-va/v)*lo)
    end
    exp(-a),absorbed,source,mean,tail
end

function shaped_segment(I,old,Q,x,y,bath)
    t,b,s,m,lo = segment_update(I,old,0.,Q,x,y,bath)
    t*I+s,m+lo,s-b*I
end

# Exit response to the emission coefficient at fixed mean. Use the
# same split as ray_weights to avoid subtracting nearly equal terms.
exit_response(x,w,v,e) = x<0.5 ? (w-v)/w : (w-e)/(x*w)

# The old profile is monotone. Its incident value should lie between
# the previous and current means and its exit between current and next.
# At the free outer exit there is no next mean to constrain it.
function monotone_emission(B,x,M,previous,following)
    w,v,_=ray_weights(x)
    H=exit_response(x,w,v,exp(-x))
    base=x*M
    left=base+(M-previous)*(w/v)
    lo,hi=minmax(base,left)
    if !isnothing(following)
        right=base+(following-M)/H
        lo=max(lo,min(base,right))
        hi=min(hi,max(base,right))
    end
    clamp(B,lo,hi)
end

function shaped_sweep!(out,old,grid,χ,q,h,boundary,bath,fit=nothing;exits=nothing,monotone=false)
    monotone && isnothing(fit) && error("Monotone reconstruction needs an inferred slope")
    n = length(χ)
    fill!(out.power_c,0.)
    fill!(out.change,0.)
    top = 0
    for j in 1:n
        top += n-j+1
        I = boundary
        upstream = (boundary,0.)
        previous = boundary
        D = 0.
        for (side,order,src,lo,dest,tail) in
                ((1,n:-1:j,old.inward,old.in_lo,out.inward,out.in_lo),
                 (2,j:n,old.outward,old.out_lo,out.outward,out.out_lo))
            for k in order
                idx = top-(n-k)
                L = grid.length[idx]
                Q,x,y = q[k]*L,χ[k]*L,L/h
                if fit===nothing
                    t,b,s,m,low = segment_update(I,src[idx],lo[idx],Q,x,y,bath)
                else
                    B,upstream = fit(src[idx],Q,L,x,upstream,bath)
                    if monotone
                        following = side==1 ? (k>j ? src[idx-1] : old.outward[idx]) :
                                               (k<n ? src[idx+1] : nothing)
                        B=monotone_emission(B,x,src[idx],previous,following)
                        previous=src[idx]
                    end
                    t,b,s,m,low = segment_update(I,src[idx],lo[idx],B,x,y,bath)
                    # Only the old profile uses B. Restore the actual
                    # emissivity Q in the implicit integral.
                    wa,va,_ = ray_weights(x+y)
                    s += wa*(Q-B)
                    m,low = Rays._store(m,low+va*(Q-B))
                end
                if side==1
                    out.outward[idx] = I
                    out.out_lo[idx] = s-b*I
                else
                    D = t*(D+out.out_lo[idx])+(s-b*out.outward[idx])
                    out.power_c[k+1] += grid.area[j]*D
                end
                I = t*I+s
                side==2 && exits!==nothing && (exits[idx]=I)
                dest[idx],tail[idx] = m,low
                out.change[k] += grid.area[j]*L*((m-src[idx])+(low-lo[idx]))
            end
        end
    end
    out.change ./= grid.volume
    Rays.moments!(out,grid)
    out
end

function inferred_emission(M,Q,L,x,upstream,bath)
    upwind,length_factor = upstream
    w,v,_ = ray_weights(x)
    e = exp(-x)
    # For mean M and integrated emission B the incident intensity is
    # (M-vB)/w. The exit is e M/w + H B.
    H = exit_response(x,w,v,e)
    # Match the two intensities at the interface. Assume only that
    # both cells have the same unknown local temporal derivative.
    rate = (w*upwind+v*Q-M)/(L*v+w*length_factor)
    B = Q-L*rate
    # Require nonnegative reconstructed intensities at BOTH ends.
    # The mean is unchanged. A negative fictitious BDF mean cannot
    # satisfy these inequalities. Leave the slope unbounded there.
    if M+bath>=0
        B = clamp(B,-e*(M+bath)/(w*H)-x*bath,(M+w*bath)/v)
    end
    B,(e*M/w+H*Q,L*H)
end
