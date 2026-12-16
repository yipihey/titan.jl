# Offline comparison of conservative initial reconstructions.
include("ion_mesh.jl")
using Test

@testset "Parabolic volume averages" begin
    # Exact volume average of r^n, independent of the quadrature.
    moment(a,b,n)=3/(3+n)*(b^(n+3)-a^(n+3))/(b^3-a^3)
    r=[0.,1.,1.6,2.4,3.,4.2,6.,8.]
    edges=[r[3],1.66,2.,2.1,r[4]]
    averages(x,n)=[moment(a,b,n) for (a,b) in zip(x,x[2:end])]
    for n in 1:3
        y=averages(r,n)
        @test shared_face(r,y,3)≈r[3]^n rtol=64eps()
        @test shared_face(r,y,4)≈r[4]^n rtol=64eps()
        if n<=2
            @test parabolic_means(r,y,3,edges)≈averages(edges,n) rtol=64eps()
        end
    end
    @test_throws ArgumentError shared_face(r,ones(7),2)
    for y in (ones(7),[1.,2.,5.,2.,1.,1.,1.],[1.,1.,1.01,20.,21.,21.,21.],
              [21.,20.,1.01,1.,1.,1.,1.],[1.,2.,17.,17.01,20.,21.,21.])
        z=parabolic_means(r,y,3,edges)
        @test all(minimum(y[2:4]).<=z.<=maximum(y[2:4]))
        @test issorted(z) || issorted(z;rev=true)
        @test sum(z.*diff(edges.^3))/sum(diff(edges.^3))≈y[3] rtol=64eps()
    end
end

function profile(out,m,s,parts)
    save_initial(out,m,s)
    for j in first(FRONT_BAND):first(FRONT_BAND)+length(FRONT_BAND)*parts
        x=s.r[j]
        g=Moving.Dyn.gravity(m,j,x,x)
        l,r=s.gas[j-1],s.gas[j]
        p=4π*x^2*(l.pressure-r.pressure)/m.dual[j-1]
        Experiment.append_row(joinpath(out,"support.csv"),
            (;face=j-1,radius=x,mass=m.enclosed[j],u=s.u[j],pressure=p,gravity=g,
              support=p/g,jump=log(l.pressure/r.pressure)))
    end
end

@testset "Reconstruct the same cloud" begin
    source,boundary,tables,archive,out=ARGS
    base,initial,_,_=clock_seed(source,boundary,tables,260)
    mkdir(out)
    z=initial.gas[11].z
    @test_throws DomainError neutral_partition(z,z[3]+z[1])
    @test_throws DomainError neutral_partition(z,0.)
    for n in (2,4,8), (tag,method) in (("t",true),("v",:vanleer),("p",:parabolic),("m",:molecular))
        name=tag*string(n)
        m,s=subdivide(base,initial,n,method)
        @test s.r[1]==s.u[1]==0
        @test all(>(0.),diff(s.r))
        @test all(>(0.),m.mass)
        @test issorted(getproperty.(s.gas[1:10+15n],:T);rev=true)
        @test issorted(getproperty.(s.gas[1:10+15n],:pressure);rev=true)
        for k in FRONT_BAND
            first=11+(k-11)*n
            idx=first:first+n-1
            mass=base.mass[k]
            a=initial.gas[k]
            @test sum(m.mass[idx])≈mass rtol=64eps()
            @test sum(m.mass[j]*s.gas[j].energy for j in idx)≈mass*a.energy atol=64eps()*mass*max(abs(a.energy),a.pressure/a.rho) rtol=0
            if method===:molecular
                for species in eachindex(a.z)
                    original=mass*a.z[species]/a.rho
                    total=sum(m.mass[j]*s.gas[j].z[species]/s.gas[j].rho for j in idx)
                    @test total≈original rtol=64eps()
                end
                for j in idx
                    b=s.gas[j]
                    @test b.z[1]>0 && b.z[3]>0
                    @test (b.z[1]+2b.z[3])/b.rho≈(a.z[1]+2a.z[3])/a.rho rtol=64eps()
                end
            else
                @test all(s.gas[j].z==a.z*(s.gas[j].rho/a.rho) for j in idx)
            end
            @test s.r[last(idx)+1]==initial.r[k+1] && s.u[last(idx)+1]==initial.u[k+1]
        end
        profile(joinpath(out,name),m,s,n)
        for file in ("start.csv","bath.csv")
            @test read(joinpath(out,name,file))==read(joinpath(archive,name,"step-1",file))
        end
    end
end
