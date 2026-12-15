# Independent stationary formal solution for a vacuum sphere with a
# prescribed piecewise constant source and extinction. No iteration of
# the material, level populations or scattered intensity.
module LWChords
using LinearAlgebra: SymTridiagonal, eigen

function gauss(n)
    x,v=eigen(SymTridiagonal(zeros(n),[i/sqrt(4i^2-1) for i in 1:n-1]))
    return (x.+1)./2,v[1,:].^2
end

# Face j sees the incident ray through shells n down to j. To obtain
# the outward intensity start with the identical ray on the far side
# and traverse the interior chord twice, once per half. Accumulate the
# difference directly to resolve the tiny central dipole.
function intensity(j,t,p,r,ext,S)
    inner=0.
    I=0.
    # Track S_local - I separately. At high optical depth the
    # incoming intensity itself can round to S_local.
    base=S[j-1]
    deficit=base
    distance(i)=sqrt((r[i]-p)*(r[i]+p))
    for k in length(S):-1:j
        length_k=distance(k+1)-distance(k)
        tau=ext[k]*length_k
        absorb=-expm1(-tau)
        I+=(S[k]-I)*absorb
        deficit=deficit*exp(-tau)+(base-S[k])*absorb
    end
    for shells in (j-1:-1:t,t:j-1)
        for k in shells
            length_k=distance(k+1)-(k==t ? 0. : distance(k))
            inner+=((S[k]-base)+deficit-inner)*(-expm1(-ext[k]*length_k))
        end
    end
    I,inner
end

function moments(r,ext,S,order)
    n=length(S)
    @assert length(r)==n+1 && length(ext)==n && first(r)==0 && all(>(0),diff(r))
    @assert all(x->0<x<Inf,ext) && all(x->0<=x<Inf,S)
    x,weights=gauss(order)
    J=zeros(n+1)
    H=zeros(n+1)
    for j in 2:n+1
        R=r[j]
        mu(i)=sqrt((R-r[i])*(R+r[i]))/R
        for t in 1:j-1
            low=mu(t+1)
            # Rationalize the cosine difference for small inner shells.
            width=(r[t+1]-r[t])*(r[t+1]+r[t])/(R^2*(mu(t)+low))
            for (a,b) in zip(x,weights)
                # Mu is quadratic in the integration coordinate to
                # resolve the square root at each grazing ray.
                m=low+width*a^2
                # Retain the impact parameter even if m rounds to one.
                p=sqrt((1-a^2)*r[t+1]^2+a^2*r[t]^2+(R*width*a)^2*(1-a^2))
                incoming,delta=intensity(j,t,p,r,ext,S)
                weight=b*a*width
                J[j]+=weight*(2incoming+delta)
                H[j]+=weight*m*delta
            end
        end
    end
    @assert all(>(0),J[2:end])
    # No direction at the origin. Only report nonzero-radius faces.
    (;J,H,h=H[2:end]./J[2:end])
end
end
