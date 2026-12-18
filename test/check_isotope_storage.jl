# Measure the reconstruction itself with a saved nonuniform burning profile.
using Titan, LinearAlgebra, ForwardDiff
using Titan.Residuals: EqLayout
using Titan.NewtonKrylov: _NKBandDual, _NKBandFastDual
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("balanced_faces.jl")

@noinline function temporary(Y,r,rc,u,n)
    balanced_faces!(Matrix{eltype(Y)}(undef,size(Y,1),n+1),Y,r,rc,u,n)
end

@noinline function stored!(R,L,Y,r,rc,u,n)
    faces = view(reshape(R,L.neqn,n+1),L.iy0+1:L.iy0+L.ny,1:n)
    Titan.Residuals.balanced_faces!(faces,Y,r,rc,u,n)
    nothing
end

seed(::Type{Float64},v,i) = v
function seed(::Type{T},v,i) where {T<:ForwardDiff.Dual}
    N = ForwardDiff.npartials(T)
    T(v,ForwardDiff.Partials(ntuple(j->j==mod1(i,N) ? v : 0.0,Val(N))))
end

function probe(::Type{T},s,L,out) where T
    n = s.nz
    r = T.(s.r)
    rc = (r[1:end-1].+r[2:end])./2
    u = T.(s.u)
    Y = [seed(T,s.Y_nuc[i,k],i) for i in 1:L.ny,k in 1:n]
    @assert eltype(Y)==T
    R = fill(T(-1.),L.neqn*(n+1))
    want = temporary(Y,r,rc,u,n)
    stored!(R,L,Y,r,rc,u,n)
    a = @allocated temporary(Y,r,rc,u,n)
    b = @allocated stored!(R,L,Y,r,rc,u,n)
    @assert b<a
    for j in 1:n+1, i in 1:L.neqn
        ref = 2<=j<=n && L.iy0<i<=L.iy0+L.ny ? want[i-L.iy0,j] : T(-1.)
        @assert R[(j-1)*L.neqn+i]===ref
    end
    row = (;scalars=sizeof(T)÷sizeof(Float64),n,species=L.ny,temporary_bytes=a,reused_bytes=b,
           matrix_bytes=sizeof(want),checked=length(R))
    println(row)
    Experiment.append_row(out,row)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(ARGS[2])
let (s,cfg) = load_checkpoint(ARGS[1])
    @assert s.nz==100 && s.step==2637+13
    for T in (Float64,_NKBandFastDual,_NKBandDual)
        probe(T,s,EqLayout(cfg),ARGS[2])
    end
end
