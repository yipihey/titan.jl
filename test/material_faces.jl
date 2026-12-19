# Check the spatial reconstruction alone at saved Eulerian endpoints.
# The EOS and both candidate reconstructions come from the same project.
using Titan, Printf, SHA, LinearAlgebra
using Titan.Residuals: graded_face, balanced_faces!, build_old_stage
using Titan.MeshMotion: vanleer_face
using Titan.Composition: AA, SPECIES
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")

mutable struct Sample
    n::Int
    outside::Int
    negative::Int
    minimum::Float64
    over::Float64
    step::Int
    j::Int
    lo::Float64
    hi::Float64
    value::Float64
end
Sample()=Sample(0,0,0,Inf,-1.,0,0,0.,0.,0.)

function tally!(s,x,a,b,step,j; unit_scale=false)
    @assert isfinite(x) && isfinite(a) && isfinite(b)
    lo,hi=minmax(a,b)
    s.n+=1
    s.minimum=min(s.minimum,x)
    s.negative+=x<0
    dist=max(lo-x,x-hi,0.)
    s.outside+=dist>0
    scale=unit_scale ? 1. : max(abs(lo),abs(hi))
    over=iszero(scale) ? (@assert iszero(dist); 0.) : dist/scale
    if over>s.over
        s.over,s.step,s.j,s.lo,s.hi,s.value=over,step,j,lo,hi,x
    end
end

function scan!(data,root,start,stop,pins)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.mesh.mode==:eulerian && !cfg.hydro.balanced_isotope_flux
    for step in start:stop
        file=joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        @assert bytes2hex(open(sha256,file))==pins[step]
        st,c=Titan.load_checkpoint(file)
        @assert st.step==step && c==cfg && st.nnuc==length(AA)
        n,r,u,x,y=st.nz,st.r,st.u,st.x_chem,st.Y_nuc
        e=build_old_stage(st,cfg).e_int
        rc=(r[1:n]+r[2:n+1])/2
        joint=similar(y)
        balanced_faces!(joint,y,r,rc,u,n)
        fields=(st.rho,e,eachrow(x)...,eachrow(y)...)
        for j in 2:n
            iszero(u[j]) && continue
            k=u[j]>0 ? j-1 : j
            for (i,q) in enumerate(fields)
                for (m,f) in enumerate((vanleer_face,graded_face))
                    v=f(q,r,rc,u[j],j,n)
                    tally!(data[i,m],v,q[j-1],q[j],step,j)
                end
            end
            for s in eachindex(AA)
                i=2+st.nspecies+s
                tally!(data[i,3],joint[s,j],y[s,j-1],y[s,j],step,j)
            end
            for (m,face) in enumerate((vanleer_face,graded_face))
                # Neutral helium is implicit. Independent interpolation
                # of both ions need not preserve their sum.
                ion(s)=face(view(x,s,:),r,rc,u[j],j,n)
                neutral(i)=1-x[3,i]-x[4,i]
                tally!(data[end-1,m],1-ion(3)-ion(4),neutral(j-1),neutral(j),step,j)
                yface(s)=face(view(y,s,:),r,rc,u[j],j,n)
                # Compare differences directly to avoid rounding the
                # initial and reconstructed baryon sums separately.
                err=sum(AA[s]*(yface(s)-y[s,k]) for s in eachindex(AA))
                tally!(data[end,m],abs(err),0.,0.,step,j;unit_scale=true)
            end
            err=sum(AA[s]*(joint[s,j]-y[s,k]) for s in eachindex(AA))
            tally!(data[end,3],abs(err),0.,0.,step,j;unit_scale=true)
        end
    end
end

function audit(lit,manifest,segments)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pins=Dict(parse(Int,first(split(row,',')))=>last(split(row,',')) for row in readlines(manifest)[2:end])
    names=["rho","energy","Hp","H2","Hep","Hepp","Dp","HD",("Y_$i" for i in SPECIES)...,"He","baryon"]
    data=[Sample() for _ in names,_ in 1:3]
    replay_tables(lit,segments[1])
    for i in 1:3:length(segments)
        scan!(data,segments[i],parse(Int,segments[i+1]),parse(Int,segments[i+2]),pins)
    end
    println("field,method,samples,outside,negative,minimum,worst,step,j,lo,hi,value")
    for (i,name) in enumerate(names), (m,method) in enumerate(("original","graded","joint"))
        s=data[i,m]
        s.n==0 && continue
        println(join((name,method,s.n,s.outside,s.negative,s.minimum,s.over,s.step,s.j,s.lo,s.hi,s.value),","))
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    audit(ARGS[1],ARGS[2],ARGS[3:end])
end
