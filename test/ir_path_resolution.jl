# Split individual half chords without changing the gas shells, impact
# annuli, path lengths, face areas, opacity or the continuous initial profile.
include("ir_schedule.jl")

function split_mean!(dest,order,d,mean,bath,length_cm,chi,q)
    # Integrate the same stationary exponential or limited ramp on each
    # subinterval. Work in total intensity until the final subtraction.
    x=big(chi)*length_cm
    w=iszero(x) ? one(x) : -expm1(-x)/x
    v=iszero(x) ? one(x)/2 : (1-w)/x
    total=mean+bath
    Q=min((big(q)+big(chi)*bath)*length_cm,total/v)
    incident=(total-v*Q)/w
    count=length(order)
    z=x/count
    a=iszero(z) ? one(z) : -expm1(-z)/z
    b=iszero(z) ? one(z)/2 : (1-a)/z
    transmission=exp(-z)
    for i in order
        value=a*incident+b*(Q/count)-bath
        dest[i,d]=value
        dest[i,d+2]=value-dest[i,d]
        incident=transmission*incident+a*(Q/count)
    end
end

function split_history(initial,g,chi,q,bath,p,shape)
    p==1 && return copy(initial)
    out=zeros(p*size(initial,1),4)
    id=0
    n=length(chi)
    for j in 1:n, k in j:n
        id+=1
        interval=(id-1)*p+1:id*p
        if !shape
            for d in 1:4
                out[interval,d].=initial[id,d]
            end
            continue
        end
        for d in 1:2
            order=d==1 ? reverse(interval) : interval
            mean=big(initial[id,d])+initial[id,d+2]
            split_mean!(out,order,d,mean,bath,g.length[id],chi[k],q[k])
        end
    end
    out
end

# The inward pass stores its incident value and emitted term for the
# cancellation-safe net power calculation when the ray returns.
function split_sweep!(out,power,old,g,chi,q,bath,p,h,::Val{shape}) where shape
    fill!(power,0.)
    n=length(chi)
    invh=inv(h)
    top=0
    for j in 1:n
        top+=n-j+1
        I=D=0.
        for d in 1:2
            for k in (d==1 ? (n:-1:j) : (j:n))
                id=top-(n-k)
                L=g.length[id]/p
                interval=(id-1)*p+1:id*p
                for i in (d==1 ? reverse(interval) : interval)
                    if shape
                        t,b,s,m,lo=segment_update(I,old[i,d],old[i,d+2],q[k]*L,chi[k]*L,L/h,bath)
                        if d==1
                            out[i,2]=I
                            out[i,4]=s-b*I
                        else
                            D=t*(D+out[i,4])+(s-b*out[i,2])
                        end
                        I=t*I+s
                    else
                        a=chi[k]+invh
                        S=(q[k]+old[i,d]*invh)/a
                        next,avg,t,b,w,v=Rays.segment(I,S,a*L)
                        m,lo=Rays.store_mean(avg,I,w,v,old[i,d],old[i,d+2],q[k],chi[k],a,invh)
                        if d==1
                            out[i,2]=I
                            out[i,4]=S
                        else
                            D=Rays.paired_difference(D,out[i,2],out[i,4],S,t,b)
                        end
                        I=next
                    end
                    out[i,d]=m
                    out[i,d+2]=lo
                end
                d==2 && (power[k]+=g.area[j]*D)
            end
        end
    end
end

function trajectory(initial,g,chi,q,bath,p,shape,steps,bins)
    current=copy(initial)
    stage=similar(initial)
    old=similar(initial)
    power=zeros(length(chi))
    fluence=zero(power)
    low=Inf
    for dt in steps, _ in 1:bins
        split_sweep!(stage,power,current,g,chi,q,bath,p,C_LIGHT*(GAMMA*(dt/bins)/2),shape)
        @. fluence+=(dt/bins)*GAMMA*(1+B_BDF)*power
        Rays.extrapolate!(old,current,stage,1.)
        Rays.extrapolate!(old,current,old,B_BDF)
        split_sweep!(stage,power,old,g,chi,q,bath,p,C_LIGHT*(C2*(dt/bins)),shape)
        @. fluence+=(dt/bins)*C2*power
        current,stage=stage,current
        for d in 1:2, i in axes(current,1)
            low=min(low,(bath+current[i,d])+current[i,d+2])
        end
    end
    power,fluence/sum(steps),low
end

function path_resolution(lit,root,out)
    (;s,geo,χ,q,bath,control,paired)=schedule_inputs(lit,root)
    mkdir(out)
    for p in (1,2,4,8,16,32), method in (:constant,:shape)
        shape=method==:shape
        initial=split_history(s.ir_history,geo.disk,χ,q,bath,p,shape)
        for (schedule,steps) in ((:direct,control),(:matched,paired)), bins in (1,8,32)
            power,average,low=trajectory(initial,geo.disk,χ,q,bath,p,Val(shape),steps,bins)
            for k in 1:s.nz
                flux=C_LIGHT*power[k]/face_area(s.r[k+1],true)
                mean_flux=C_LIGHT*average[k]/face_area(s.r[k+1],true)
                Experiment.append_row(joinpath(out,"flux.csv"),(;p,method,schedule,bins,k,flux,low,mean_flux))
            end
        end
        println("pieces=$p method=$method")
        flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && path_resolution(ARGS...)
