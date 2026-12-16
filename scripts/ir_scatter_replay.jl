# Reconstruct accepted Run 66 profiles. Each trial starts from identical
# old rays and identical material coefficients. Only the original two-pass
# field supplies the history of the next interval.
using HDF5, TOML
import Titan.TimeRays as Rays
using ForwardDiff: value
include("experiment.jl")
include("ir_characteristics.jl")
include("ir_scatter_acceleration.jl")
const CT=Characteristics

function converge!(result,p,old,a,initial,tol,limit,accelerate)
    (;chi,h,bath,scatter,q,first)=a
    out=initial
    seed=first
    inner=0
    for pass in 2:limit
        residual=scatter_defect(out.average.-seed,scatter,h,bath,out.energy)
        if residual<=tol
            return (;pass,inner,residual,out,p)
        end
        if accelerate
            seed,n=scatter_prediction(old.grid,chi,h,bath,scatter,seed,out,tol,limit)
            inner+=n
        else
            seed=copy(out.average)
        end
        emit=q.+scatter.*(seed.-first)
        CT.advance!(result,old,old.grid,chi,emit,h,bath;pressure=p,projection=Val(:moment))
        out=result
    end
    error("Scattering unresolved")
end

function replay(folder,config,dest)
    solver=TOML.parsefile(config)["solver"]
    tol,limit=solver["newton_tol"],solver["newton_max_iter"]
    @assert tol==1e-6 && limit==25 && Threads.nthreads()==1
    mkdir(dest)
    r=h5read(joinpath(folder,"step-1.h5"),"r")
    geo=Rays.geometry(r)
    g=geo.disk
    old,current,plain,fast,ref=ntuple(_->CT.Field(g),5)
    pressure=CT.Pressure(geo)
    function run!(buffer,a,epsilon,accelerate)
        p=CT.Pressure(geo)
        ans=converge!(buffer,p,old,a,current,epsilon,limit,accelerate)
        if ans.pass==2
            return merge(ans,(;p=pressure))
        end
        ans
    end
    for k in 1:230
        data=h5open(read,joinpath(folder,"step-$k.h5"))
        @assert data["r"]==r
        for i in 1:2
            f=data[string(i)]
            a=(;chi=f["χ"],h=f["h"],bath=f["bath"],scatter=f["scatter"],q=f["q"],first=f["first"])
            @assert old.energy==f["stored"] && all(>=(0),a.scatter)
            CT.advance!(current,old,g,a.chi,a.q,a.h,a.bath;pressure,projection=Val(:moment))
            @assert current.energy==f["energy"] && current.average==f["average"]
            @assert current.power_c==f["power_c"] && pressure.average==f["pressure"]
            if k>=200
                baseline=scatter_defect(current.average.-a.first,a.scatter,a.h,a.bath,current.energy)
                # Give the reference three additional decimal digits.
                control=run!(ref,a,tol/1000,false)
                for (buffer,accel) in ((plain,false),(fast,true))
                    timing=@timed run!(buffer,a,tol,accel)
                    b=timing.value
                    total=a.bath.+control.out.energy
                    mean=a.bath.+control.out.average
                    endpoint=maximum(abs.((b.out.energy.-control.out.energy)./total))
                    average=maximum(abs.((b.out.average.-control.out.average)./mean))
                    angular=maximum(abs.((b.p.average.-control.p.average)./mean))
                    power=maximum(abs(b.out.power_c[j+1]-control.out.power_c[j+1])/
                                  (4π*r[j+1]^2*mean[j]) for j in eachindex(mean))
                    row=(;step=k,stage=i,accel,baseline,b.pass,b.inner,b.residual,
                        reference=control.pass,tighter=control.residual,endpoint,average,angular,power)
                    Experiment.append_row(joinpath(dest,"stages.csv"),row)
                    Experiment.append_row(joinpath(dest,"time.csv"),
                        (;step=k,stage=i,accel,timing.time,timing.compile_time,timing.bytes))
                end
            end
            CT.reduce_history!(current,128)
            @assert length(current.pieces)==f["pieces"]
            old,current=current,old
        end
    end
end
length(ARGS)==3 || error("Expected SERIES CONFIG NEW_DIR")
replay(ARGS...)
