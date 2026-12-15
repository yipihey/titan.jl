# Prescribed switch-on in a transparent sphere. Units are c=R=1.
# The background has unit intensity. Histories carry its excess.
using Test
include("../scripts/ir_history_fit.jl")

# For each emission direction, the fraction still inside after travel d
# equals the overlap of two balls (source radius a and cloud radius 1)
# divided by the source volume. Integrate the two cap volumes in d.
function continuum(a,t)
    setprecision(BigFloat,192) do
        a,t=BigFloat(a),BigFloat(t)
        b,p=1-a,1+a
        t<=b && return 0.
        d=min(t,p)
        logterm=iszero(b) ? zero(b) : 3p^2*b^2*log(d/b)
        integral=(d^4-b^4)/4-3(p^2+b^2)*(d^2-b^2)/2+
                 (2p^3+6p*b^2)*(d-b)-logterm
        Float64((t-b-integral/(16a^3))/t)
    end
end

function discrete(g,k,t)
    # For a chord with half lengths L through the sphere and l through
    # the emitter, integrate max(t-s,0) from s=L-l to L+l.
    n=length(g.volume)
    index=1
    energy=0.
    for j in 1:k
        L=sum(view(g.length,index:index+n-j))
        l=sum(view(g.length,index:index+k-j))
        span=clamp(t-L+l,0.,2l)
        energy+=g.area[j]*span*(t-L+l-span/2)
        index+=n-j+1
    end
    energy/(t*sum(view(g.volume,1:k)))
end

function propagate(file,r,k,times,parts,bins,kind,sweep)
    grid=Rays.disk(r)
    n=length(grid.volume)
    χ=zeros(n)
    q=Float64.(collect(1:n).<=k)
    scale=sum(grid.volume.*q)
    h=zeros(length(grid.length),4)
    stage,tr,bdf=similar(h),similar(h),similar(h)
    a,b=Rays.field(grid,stage),Rays.field(grid,h)
    energy=0.
    low=0.
    for (i,t) in enumerate(times)
        dt=(t-(i==1 ? 0. : times[i-1]))/bins
        for _ in 1:bins
            sweep(a,b,grid,χ,q,GAMMA*dt/2,0.)
            Rays.extrapolate!(tr,h,stage,1.)
            Rays.extrapolate!(bdf,h,tr,B_BDF)
            sweep(b,Rays.field(grid,bdf),grid,χ,q,C2*dt,0.)
            low=min(low,minimum(view(tr,:,1:2)),minimum(view(h,:,1:2)))
            energy+=dt*(GAMMA*(1+B_BDF)*a.power_c[end]+C2*b.power_c[end])
        end
        exact=continuum(r[k+1],t)
        native=discrete(grid,k,t)
        escaped=energy/(t*scale)
        defect=(energy+sum(grid.volume.*b.energy))/(t*scale)-1
        # Allow roundoff to accumulate linearly with the number of
        # two-stage updates. The factor 64 covers the moment and flux
        # reductions on these meshes. This tests conservation only.
        @test abs(defect)<=i*bins*64eps()
        @test 1+low>0
        Experiment.append_row(file,(;kind,parts,bins,source=k÷parts,radius=r[k+1],i,t,
            escaped,native,exact,transport=escaped-native,geometry=native-exact,low,defect))
    end
end

function main(root,pin,out)
    ispath(out) && error("Need fresh output")
    verify_cloud_inputs(root,pin,0,23)
    _,cfg=load_checkpoint(joinpath(root,"ck/ck_000000000.h5"))
    initial=archived_cloud_state(root,cfg,0)
    R=last(initial.r)
    r=initial.r./R
    times=[archived_cloud_state(root,cfg,i).time*C_LIGHT/R for i in 1:23]
    @test initial.nz==100 && first(r)==0. && r[end]==1.
    @test continuum(.25,.75)==0.
    @test continuum(1.,1.)≈(3/4)*(1/2-1/48)
    @test continuum(1.,3.)≈.75
    for parts in (1,2,4)
        mesh=[x+(y-x)*(u/parts) for (x,y) in zip(r,r[2:end]) for u in 0:parts-1]
        push!(mesh,1.)
        for source in (90,100), bins in (1,2,4,8)
            for (kind,sweep) in ((:constant,Rays.advance!),(:shape,shaped(1.)),
                                 (:fit,(a...)->fit_sweep!(a...,1.)),
                                 (:monotone,(a...)->shaped_sweep!(a...,1.,inferred_emission;monotone=true)))
                propagate(out,mesh,source*parts,times,parts,bins,kind,sweep)
            end
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

@testset "Finite light travel on the cloud grid" begin
    @test_throws ErrorException shaped_sweep!(ntuple(_->nothing,8)...;monotone=true)
    for x in (0.,1e-9,0.5,10.), M in (-.25,.25)
        w,v,_=ray_weights(x)
        for B in (-100.,100.)
            @test monotone_emission(B,x,M,M,M)==x*M
            @test monotone_emission(B,x,M,M-.1,M-.1)==x*M
            for sign in (-1.,1.)
                slope=monotone_emission(B,x,M,M-sign*.1,M+sign*.03)
                incident=(M-v*slope)/w
                outgoing=incident*exp(-x)+w*slope
                @test -8eps()<=sign*(M-incident)<=.1+8eps()
                @test -8eps()<=sign*(outgoing-M)<=.03+8eps()
            end
        end
    end
    main(ARGS...)
end
