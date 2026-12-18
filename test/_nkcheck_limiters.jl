# Finite differences along the radiation branches selected by D1.
# Only loaded by the production tests. Forward to the ordinary methods
# outside this check, including any calls from another task.
module D1Limiters
using Test, LinearAlgebra, ForwardDiff, Titan
using Titan.Residuals, Titan.NewtonKrylov, Titan.MeshMotion
import Titan.BezierVEF: bezier_layers!
import Titan.Residuals: _radiation_face_energy
using ForwardDiff: value

const owner = Ref{Union{Nothing,Task}}(nothing)
const mode = Ref(:ordinary)
const layers = Tuple{Vector{Float64},Vector{Float64}}[]
const faces = Tuple{Vector{Float64},Vector{Float64},Vector{Float64},Float64}[]
const ngroup = Ref(0)
const nface = Ref(0)

# H = 1/(a/x+(1-a)/y) is the minimum of
# x q^2/a + y (1-q)^2/(1-a) over q for x,y > 0 (maximum for x,y < 0).
# Keep the stationary q of the unperturbed slopes. The tangent is
# unchanged because the derivative with respect to q vanishes there.
# This extension has no pole when the perturbed slopes reverse.
function stationary(x,y,a,X,Y,A,base)
    (X>0 && Y>0 || X<0 && Y<0) || return 0.
    d = A*Y + (1-A)*X
    q = A*Y/d
    r = (1-A)*X/d
    base + (x/a-X/A)*q^2 + (y/(1-a)-Y/(1-A))*r^2
end

function gradients(s,t,k)
    hm=(t[k-1]+t[k])/2
    hp=(t[k]+t[k+1])/2
    @assert hm>0 && hp>0
    ((s[k]-s[k-1])/hm,(s[k+1]-s[k])/hp,(1+hp/(hp+hm))/3)
end

function controls(s,t,m,k,n)
    h=(t[k]+t[k+1])/2
    left = s[k]+0.5*h*m[k]
    right = s[k+1]-0.5*h*m[k+1]
    k==1 ? right : k+1==n ? left : 0.5*(left+right)
end

function fixed_layers!(sl,cl,sr,s,t,n,S,T)
    m=zeros(n); M=zeros(n)
    for k in 2:n-1
        M[k]=Titan.BezierVEF._bzyp(S,T,k)
        m[k]=stationary(gradients(s,t,k)...,gradients(S,T,k)...,M[k])
    end
    for k in 1:n-1
        C=controls(S,T,M,k,n)
        low,high=S[k]<=S[k+1] ? (k,k+1) : (k+1,k)
        c=C<S[low] ? s[low] : C>S[high] ? s[high] : controls(s,t,m,k,n)
        a=t[k]/(t[k]+t[k+1])
        b=1-a
        v=b*b*s[k]+2a*b*c+a*a*s[k+1]
        sl[2k]=s[k]; cl[2k]=b*s[k]+a*c; sr[2k]=v
        sl[2k+1]=v; cl[2k+1]=b*c+a*s[k+1]; sr[2k+1]=s[k+1]
    end
    # The original routine has already supplied the two boundary halves.
    nothing
end

function bezier_layers!(sl::Vector{T},cl::Vector{T},sr::Vector{T},
                        s::Vector{T},t::Vector{T},n::Int) where {T<:Real}
    invoke(bezier_layers!,Tuple{AbstractVector{T},AbstractVector{T},AbstractVector{T},AbstractVector{T},AbstractVector{T},Int},sl,cl,sr,s,t,n)
    (mode[]===:ordinary || current_task() !== owner[]) && return nothing
    g=(ngroup[]+=1)
    if mode[]===:capture
        push!(layers,(value.(s),value.(t)))
    elseif mode[]===:fixed
        @assert T===Float64
        fixed_layers!(sl,cl,sr,s,t,n,layers[g]...)
    end
    nothing
end

function fixed_face(e,r,c,j,n,E,R,C,U)
    k=U>=0 ? j-1 : j
    m=0.
    if 1<k<n
        x(a,b,c)=0.5*(a[k]-a[k-1])/(c[k]-b[k])
        y(a,b,c)=0.5*(a[k+1]-a[k])/(b[k+1]-c[k])
        m=stationary(x(e,r,c),y(e,r,c),0.5,x(E,R,C),y(E,R,C),0.5,vanleer_slope(E,R,C,k,n))
    end
    face=vanleer_face(E,R,C,U,j,n)
    low,high=E[j-1]<=E[j] ? (j-1,j) : (j,j-1)
    face<E[low] ? e[low] : face>E[high] ? e[high] : e[k]+m*(r[j]-c[k])
end

function _radiation_face_energy(e::Vector{T},r::Vector{T},c::Vector{T},u::T,
                                j::Int,n::Int) where {T<:Real}
    base=invoke(_radiation_face_energy,Tuple{Any,Any,Any,Any,Any,Any},e,r,c,u,j,n)
    (mode[]===:ordinary || current_task() !== owner[]) && return base
    i=(nface[]+=1)
    if mode[]===:capture
        push!(faces,(value.(e),value.(r),value.(c),value(u)))
    elseif mode[]===:fixed
        @assert T===Float64 && j==2+mod(i-1,n-1)
        return fixed_face(e,r,c,j,n,faces[i]...)
    end
    base
end

# Save only primal inputs from the actual AD pass. Extend the selected
# slopes for Float64 differences, including their optical-depth weights.
# No extended value enters the Newton solver or its AD product.
function check(st,cfg,bc,phase)
    @assert owner[]===nothing && cfg.mesh.mode===:lagrangian
    L=EqLayout(cfg)
    n=(st.nz+1)*L.neqn
    sc=compute_scales(st,cfg)
    old=build_old_stage(st,cfg)
    args=(st,old,sc,cfg,bc,L,st.dt_next,1.)
    v=[0.7*sin(1.3*i+0.5+phase)+0.3*cos(0.7*i+phase) for i in 1:n]
    v[L.iu]=0.
    v ./= norm(v)
    ad=zeros(n)
    jv_ad!(ad,v,args...)
    base=zeros(n)
    residual!(base,zeros(n),args...)
    @test all(isfinite,ad)
    function evaluate(x)
        ngroup[]=nface[]=0
        R=similar(x)
        residual!(R,x,args...)
        @assert ngroup[]==L.ng && nface[]==L.ng*(st.nz-1) && all(isfinite,R)
        R
    end
    try
        owner[]=current_task()
        mode[]=:capture
        ngroup[]=nface[]=0
        again=zeros(n)
        jv_ad!(again,v,args...)
        @test again == ad
        @test length(layers)==L.ng && length(faces)==L.ng*(st.nz-1)
        mode[]=:fixed
        @test evaluate(zeros(n)) == base
        hs=(1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)
        fd=[(evaluate(h.*v)-evaluate(-h.*v))/(2h) for h in hs]
        for eq in (idx_E(L,1),idx_F(L,2),idx_F(L,4))
            rows=eq:L.neqn:n
            scale=maximum(abs,view(ad,rows))
            errors=[abs(f[i]-ad[i])/max(abs(f[i]),abs(ad[i]),1e-10*scale,1e-30)
                    for i in rows, f in fd]
            best=maximum(minimum(errors,dims=2))
            pair=maximum(minimum(max.(errors[:,1:end-1],errors[:,2:end]),dims=2))
            @info "D1 selected radiation branches" phase eq best pair
            @test best < 1e-6 && pair < 1e-5
        end
    finally
        mode[]=:ordinary
        owner[]=nothing
        empty!(faces)
        empty!(layers)
    end
end

function check_stationary()
    @testset "Stationary extension of a harmonic slope" begin
        for s in (-1.,1.), ratio in (1.e-12,0.125,1.,8.,1.e12), a in (1/3,1/2,2/3)
            p=[s,ratio*s,a]
            exact(v)=v[1]*v[2]/(v[3]*v[2]+(1-v[3])*v[1])
            extension(v)=stationary(v...,p...,exact(p))
            @test extension(p)==exact(p)
            # Scale by the full gradient. The quotient can cancel a small component.
            @test ForwardDiff.gradient(exact,p) ≈ ForwardDiff.gradient(extension,p) rtol=32eps()
            @test isfinite(extension([1.,-1.,0.5]))
        end
        for (x,y) in ((-1.,1.),(1.,-1.),(0.,0.),(-1.,0.),(0.,1.))
            @test stationary(1.,1.,0.5,x,y,0.5,0.)==0.
        end
    end
end
end
