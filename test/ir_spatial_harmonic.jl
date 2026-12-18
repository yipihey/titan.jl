# Same imposed periodic signal as ir_harmonic.jl. Diagonalize the
# two-stage time derivative, then verify against both stage equations.
include("ir_harmonic.jl")
include("../scripts/ir_spatial.jl")

function time_modes(steps)
    lag=cispi(-2/steps)
    mid=(lag+cispi(-2*(1-GAMMA)/steps))/2
    # Coordinates are TR midpoint and BDF endpoint relative to the final
    # phase. Old value = lag times endpoint. Use det / large for small.
    c=-2*(1+B_BDF)/C2
    d=(1+(1+2B_BDF)*lag)/C2
    tr=2/GAMMA+d
    det=2*(1-lag)/(GAMMA*C2)
    root=sqrt(tr^2-4det)
    u,v=(tr+root)/2,(tr-root)/2
    l=abs(u)>abs(v) ? u : v
    s=det/l
    function mode(x,y)
        # Endpoint component of the projector (D-yI)/(x-yI) applied to
        # the prescribed temporal source (mid,1). Recover its midpoint.
        z=(c*mid+d-y)/(x-y)
        m=(x-d)*z/c
        (;x,m,z)
    end
    (;lag,mid,left=mode(l,s),right=mode(s,l))
end

@inline function propagate_mode(P,t,x,y,q)
    SpatialIR.raw(P,q*t.z,0.,0.,x,t.x*y)
end

function harmonic(g,chi,q,h,t)
    (;left,right,mid,lag)=t
    n=length(chi)
    flux=0.0im
    mismatch=0.
    margin=1.
    for j in eachindex(g.area)
        p=r=0.0im
        for span in (n:-1:g.turn[j],g.turn[j]:n), k in span
            i=g.offset[j]+k
            L=g.length[i]
            x,y,Q=L*chi[k],L/h,L*q[k]
            l=propagate_mode(p,left,x,y,Q)
            s=propagate_mode(r,right,x,y,Q)
            Z=l .+ s
            M=(left.m/left.z).*l .+ (right.m/right.z).*s
            tr=2 .* M .- lag.*Z
            prev=(1+B_BDF).*tr .- (B_BDF*lag).*Z
            # Check the physical stages in the original basis, independently
            # of the modal recurrence. The reference bath is 16 amplitudes.
            tr_in=(left.m/left.z)*p+(right.m/right.z)*r
            u=SpatialIR.raw(tr_in,Q*mid,lag*Z[2],lag*Z[3],x,2y/GAMMA)
            v=SpatialIR.raw(p+r,Q,prev[2],prev[3],x,y/C2)
            mismatch=max(mismatch,maximum(abs,u.-M),maximum(abs,v.-Z))
            for a in (M,Z,tr)
                margin=min(margin,1-(abs(a[2])+abs(a[3])/3)/16)
            end
            margin=min(margin,1-max(abs(M[1]),abs(Z[1]))/16)
            p,r=l[1],s[1]
        end
        flux+=g.area[j]*(p+r)
    end
    (;flux=flux/sum(g.area),mismatch,margin)
end

function periodic(path,out)
    @assert !ispath(out)
    open(out,"w") do io
        println(io,"source,rings,pieces,period,steps,segments,real,imag,mismatch,margin")
        periodic_inputs(path) do g,chi,q,bath,h,source,rings,pieces,period,steps
            v=harmonic(g,chi,q,h,time_modes(steps))
            @assert v.margin>0 && isfinite(v.mismatch)
            println(io,join((source,rings,pieces,period,steps,length(g.length),
                real(v.flux),imag(v.flux),v.mismatch,v.margin),','))
        end
    end
end

periodic(ARGS...)
