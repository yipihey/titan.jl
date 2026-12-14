# Test-only specializations in a fresh single-threaded process. Do not load
# these into an advancing solver. No branch extension runs on an AD value.
withenv("TITAN_GATES_ONLY"=>"probe") do
    include(joinpath(dirname(Base.active_project()),"test","test_production_gates.jl"))
end
import Titan.BezierVEF: bezier_layers!
import Titan.Residuals: _radiation_face_energy
using ForwardDiff: value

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
    mode[]===:ordinary && return nothing
    g=(ngroup[]+=1)
    if mode[]===:capture
        push!(layers,(value.(s),value.(t)))
    elseif mode[] in (:bezier,:both)
        @assert T===Float64
        fixed_layers!(sl,cl,sr,s,t,n,layers[g]...)
    end
    nothing
end

function fixed_face(e,r,c,j,n,E,R,C,U)
    k=U>=0 ? j-1 : j
    m=0.
    if 1<k<n
        x(a,b)=(a[k]-a[k-1])/(b[k]-b[k-1])
        y(a,b)=(a[k+1]-a[k])/(b[k+1]-b[k])
        m=stationary(x(e,c),y(e,c),0.5,x(E,C),y(E,C),0.5,vanleer_slope(E,C,k,n))
    end
    face=vanleer_face(E,R,C,U,j,n)
    low,high=E[j-1]<=E[j] ? (j-1,j) : (j,j-1)
    face<E[low] ? e[low] : face>E[high] ? e[high] : e[k]+m*(r[j]-c[k])
end

function _radiation_face_energy(e::Vector{T},r::Vector{T},c::Vector{T},u::T,
                                j::Int,n::Int) where {T<:Real}
    base=invoke(_radiation_face_energy,Tuple{Any,Any,Any,Any,Any,Any},e,r,c,u,j,n)
    mode[]===:ordinary && return base
    i=(nface[]+=1)
    if mode[]===:capture
        push!(faces,(value.(e),value.(r),value.(c),value(u)))
    elseif mode[] in (:work,:both)
        @assert T===Float64 && j==2+mod(i-1,n-1)
        return fixed_face(e,r,c,j,n,faces[i]...)
    end
    base
end

function check_ladder(path,st,cfg,bc)
    @assert Threads.nthreads()==1 && cfg.mesh.mode===:lagrangian && !ispath(path)
    L=EqLayout(cfg)
    n=(st.nz+1)*L.neqn
    sc=compute_scales(st,cfg); old=build_old_stage(st,cfg)
    function evaluate(x,choice)
        mode[]=choice
        ngroup[]=nface[]=0
        R=similar(x)
        residual!(R,x,st,old,sc,cfg,bc,L,st.dt_next,1.;lresp_mode=eltype(x)===Float64 ? 0 : 2)
        if choice!==:ordinary
            @assert ngroup[]==L.ng && nface[]==L.ng*(st.nz-1)
        end
        @assert all(isfinite,R)
        R
    end
    open(path,"w") do file
        println(file,"phase,eq,node,h,ad,raw,work,bezier,both")
        for phase in (0.,π/2)
            empty!(layers); empty!(faces)
            v=[0.7*sin(1.3*i+0.5+phase)+0.3*cos(0.7*i+phase) for i in 1:n]
            v[L.iu]=0.; v ./= norm(v)
            mode[]=:ordinary
            jv=zeros(n)
            jv_ad!(jv,v,st,old,sc,cfg,bc,L,st.dt_next,1.)
            D=NewtonKrylov._NKJvDual
            dual=evaluate([D(0.,ForwardDiff.Partials((u,))) for u in v],:capture)
            @assert ForwardDiff.partials.(dual,1)==jv
            base=evaluate(zeros(n),:ordinary)
            for choice in (:work,:bezier,:both)
                z=evaluate(zeros(n),choice)
                @assert base == z
            end
            flush(stdout)
            for h in (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)
                fd=[(evaluate(h.*v,m)-evaluate(-h.*v,m))/(2h) for m in (:ordinary,:work,:bezier,:both)]
                for eq in (idx_E(L,1),idx_F(L,2),idx_F(L,4))
                    scale=maximum(abs,@view jv[eq:L.neqn:end])
                    for k in 1:st.nz+1
                        i=(k-1)*L.neqn+eq
                        denom=max(abs(fd[1][i]),abs(jv[i]),1e-10*scale,1e-30)
                        println(file,join((phase,eq,k,h,jv[i],((y[i]-jv[i])/denom for y in fd)...),','))
                    end
                end
            end
            flush(file)
        end
    end
end

using Serialization
if abspath(PROGRAM_FILE)==(@__FILE__)
    data=length(ARGS)==2 ? deserialize(ARGS[2]) : _state_abn02(nz=100,nsteps=2)
    check_ladder(ARGS[1],data...)
end
