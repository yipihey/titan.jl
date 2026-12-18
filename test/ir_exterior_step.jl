# Frozen exterior opacity. A maintained unit contrast enters the outward
# hemisphere at the last matched face. The unperturbed unit bath is in
# equilibrium. No changes to emission, scattering sources or gas.
using Titan
using Titan.Constants: C_LIGHT
using Titan.Trbdf2: GAMMA, C2, B_BDF
import Titan.TimeRays as Rays

function illumination(r,chi,first,duration,steps,pieces)
    n=length(chi)
    @assert length(r)==n+1 && 1<first<=n && all(>=(0.),chi)
    g=Rays.disk(r)
    mean=zeros(n)
    last=zeros(n)
    loss=tail=0.
    minimum_total=1.
    htr=C_LIGHT*(GAMMA*(duration/steps))/2
    hbdf=C_LIGHT*(C2*(duration/steps))
    # Use new histories for every impact annulus. There is no change
    # to the other rays and the inward signal is zero.
    for i in 1:first-1
        old=fill((0.,0.),(n-first+1)*pieces)
        area=g.area[i]/(pi*r[first]^2)
        for step in 1:steps
            tr=endvalue=1.
            for k in first:n
                L=g.length[g.offset[i]+k]/pieces
                x=chi[k]*L
                for p in 1:pieces
                    idx=(k-first)*pieces+p
                    a=old[idx]
                    # Enforce the incident branch of the reconstruction
                    # for this linear test. A limited input invalidates it.
                    w=Rays.ray_weights(x)[1]
                    @assert a[1]+w>=0
                    e,_,s,m,t=Rays.reconstructed_segment(tr,a...,0.,x,L/htr,1.)
                    tr=e*tr+s
                    middle=Rays.extrapolate(a...,m,t,1.)
                    prior=Rays.extrapolate(a...,middle...,B_BDF)
                    @assert prior[1]+w>=0
                    f,_,q,b,u=Rays.reconstructed_segment(endvalue,prior...,0.,x,L/hbdf,1.)
                    endvalue=f*endvalue+q
                    old[idx]=(b,u)
                    minimum_total=min(minimum_total,1+tr,1+endvalue,1+middle[1],1+b)
                    # In units of the total injected fluence. Accumulate
                    # true absorption and storage, retaining the signs.
                    term=area*L*((b-a[1])/(C_LIGHT*duration)+
                                 chi[k]*((1-C2)*m+C2*b)/steps)
                    # Millions of terms for the highest path resolution.
                    loss,rem=Titan.State.time_sum(loss,term)
                    tail+=rem
                end
                mean[k]+=area*((1-C2)*tr+C2*endvalue)/steps
                step==steps && (last[k]+=endvalue*area)
            end
        end
    end
    (;mean,last,loss=loss+tail,minimum_total)
end

function numeric_table(path)
    header,lines...=readlines(path)
    fields=split(header,',')
    [Dict(zip(fields,parse.(Float64,split(line,',')))) for line in lines]
end

first_quarter(path)=filter(m->(m["parts"],m["seq"],m["theta"])==(4.,1.,.5),numeric_table(path))

function material(source)
    # Use the actual first TR material of the four-step trial.
    selected=first_quarter(joinpath(source,"medium.csv"))
    @assert !isempty(selected) && [m["k"] for m in selected]==1:length(selected)
    r=vcat(0.,[m["r"] for m in selected])
    chi=[m["chi"] for m in selected]
    edge=1+findlast(m->m["tie"]<1,selected)
    beam=only(first_quarter(joinpath(source,"beams.csv")))
    duration=2*beam["h"]/(C_LIGHT*GAMMA)
    r,chi,edge,duration
end

function signal(source,output)
    r,chi,edge,duration=material(source)
    @assert !ispath(output)
    open(output,"w") do file
        println(file,"source,seconds,pieces,steps,face,mean,last,loss,minimum_total")
        for pieces in (1,4,16,64), steps in (1,2,4,8,16,32,64)
            v=illumination(r,chi,edge,duration,steps,pieces)
            for k in edge:length(chi)
                println(file,join((edge,duration,pieces,steps,k+1,v.mean[k],v.last[k],
                                   v.loss,v.minimum_total),','))
            end
            flush(file)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    signal(ARGS...)
end
