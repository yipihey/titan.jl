# Measure composition sums for all species, keeping pre-existing drift
# separate from additional error introduced by the face reconstruction.
using Titan, LinearAlgebra
using Titan.MeshMotion: vanleer_face, face_area
using Titan.Trbdf2: GAMMA, C2, B_BDF
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("burning_fixture.jl")
include("balanced_faces.jl")

fraction(y) = sum(i->AA[i]*BigFloat(y[i]),eachindex(AA))

function measure(a,b,h,theta,mode)
    @assert a.r==b.r && a.nnuc==b.nnuc==length(AA)
    interp(x,y) = theta*y+(1-theta)*x
    r = a.r
    rc = (r[1:end-1].+r[2:end])./2
    u = interp.(a.u,b.u)
    rho = interp.(a.rho,b.rho)
    Y = interp.(a.Y_nuc,b.Y_nuc)
    n = b.nz
    joint = mode in JOINT_TRIALS || mode in TYPED_BURNING_TRIALS
    F = similar(Y)
    if joint
        balanced_faces!(F,Y,r,rc,u,n)
    else
        face = mode=="bounded" ? graded_face : vanleer_face
        for j in 2:n, i in eachindex(AA)
            F[i,j] = face(view(Y,i,:),r,rc,u[j],j,n)
        end
    end
    cell = [fraction(view(Y,:,k)) for k in 1:n]
    dest = [fraction(view(b.Y_nuc,:,k)) for k in 1:n]
    dm = zeros(n-1)
    extra,absolute = similar(dm),similar(dm)
    overshoot = 0.
    for j in 2:n
        k = u[j]>=0 ? j-1 : j
        f = fraction(view(F,:,j))
        extra[j-1] = Float64(f-cell[k])
        absolute[j-1] = Float64(f-1)
        dm[j-1] = h*face_area(r[j],true)*u[j]*vanleer_face(rho,r,rc,u[j],j,n)
        for i in eachindex(AA)
            lo,hi = minmax(Y[i,j],Y[i,j-1])
            overshoot = max(overshoot,F[i,j]-hi,lo-F[i,j])
        end
    end
    # A nominally normalized donor has Σ AᵢYᵢ = 1. Both the pre-existing
    # departures and the added ones enter the actual advective flux.
    idx = argmax(abs.(extra))
    (;j=idx+1,increment=extra[idx],worst_face=maximum(abs,absolute),
      cell=Float64(maximum(x->abs(x-1),dest)),k=argmax(abs.(dest.-1)),overshoot,
      flux_g=sum(abs,dm.*extra),transport_g=sum(abs,dm),
      at28=extra[27],D28=F[2,28],initial=Float64(maximum(k->abs(fraction(view(a.Y_nuc,:,k))-1),1:n)))
end

function report(root,mode,out)
    @assert mode in ("gravity","finer","bounded",JOINT_TRIALS...,TYPED_BURNING_TRIALS...)
    (;st,cfg) = fixture("deuterium",true;joint=mode in TYPED_BURNING_TRIALS)
    load(path) = begin
        b,c = Titan.load_checkpoint(path)
        @assert c==cfg
        b
    end
    path = joinpath(root,mode)
    for line in readlines(joinpath(path,"steps.csv"))[2:end]
        n,i = parse.(Int,split(line,',')[1:2])
        dir = joinpath(path,string(n))
        a = i==1 ? st : load(joinpath(dir,"end-$(i-1).h5"))
        mid = load(joinpath(dir,"tr-$i.h5"))
        b = load(joinpath(dir,"end-$i.h5"))
        @assert b.step==a.step+1==st.step+i
        for (stage,l,r,w,t) in ((1,a,mid,GAMMA*(1+B_BDF),0.5),(2,mid,b,C2,1.))
            result = measure(l,r,b.dt*w,t,mode)
            Experiment.append_row(out,(;mode,n,i,stage,result...))
        end
    end
end
@assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(ARGS[2])
for mode in ARGS[3:end]
    report(ARGS[1],mode,ARGS[2])
end
