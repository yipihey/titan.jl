# Standalone microbenchmark. Only load fields created locally by graded_ray_input.jl.
using Metal, KernelAbstractions, Serialization

@inline function mtl_moments(t)
    if abs(t)<0.0625f0
        w = evalpoly(t,(0.5f0,-1f0/6,1f0/24,-1f0/120,1f0/720,-1f0/5040,
                        1f0/40320,-1f0/362880,1f0/3628800))
        q = muladd(-t,w,1f0)
        return muladd(-t,q,1f0),q,w
    end
    e = exp(-t)
    q = (1f0-e)/t
    e,q,(1f0-q)/t
end

@kernel function trace_rays!(dest,profile,path,alpha,eta,chi,emission,bg,nz)
    b,l,i = @index(Global,NTuple)
    @inbounds begin
        intensity = bg[l]
        for leg in 1:2
            k = leg==1 ? nz : i
            for _ in i:nz
                ds = path[k,i]
                p = profile[b,k,i,leg]*ds
                e,q,_ = mtl_moments(alpha[l,k]*p+chi[l,k]*ds)
                intensity = intensity*e+(eta[l,k]*p+emission[l,k]*ds)*q
                k += leg==1 ? -1 : 1
            end
        end
        dest[b,l,i] = intensity
    end
end

function intensity_units(data,L,P)
    (;eta,emission,bg) = data
    source = max.(bg,vec(maximum(abs,eta;dims=2)).*(L*P),
                  vec(maximum(abs,emission;dims=2)).*L)
    replace!(source,0.0=>1.0)
end

function normalize_inputs(data)
    (;profile,path,alpha,eta,chi,emission,bg) = data
    # One common intensity unit per transition along the entire ray.
    # Derive units from the inputs alone, without a reference solution.
    L,P = maximum(path),maximum(profile)
    source = intensity_units(data,L,P)
    scaled = (;profile=profile./P,path=path./L,alpha=alpha.*(L*P),
              eta=eta.*(L*P)./source,chi=chi.*L,emission=emission.*L./source,bg=bg./source)
    scaled,reshape(source,1,:,1)
end

function trial(data,source,reference,mode)
    dims = size(reference)
    println(mode)
    for (key,v) in pairs(data)
        println((;key,nonzero=count(!iszero,v),below_normal=count(x->0<abs(x)<floatmin(Float32),v)))
    end
    out = Metal.zeros(Float32,dims...)
    backend = get_backend(out)
    kernel = trace_rays!(backend,(32,4,1))
    upload() = map(x->MtlArray(Float32.(x)),values(data))
    function sweep(args)
        kernel(out,args...,dims[3];ndrange=dims)
        KernelAbstractions.synchronize(backend)
    end
    args = upload()
    sweep(args)
    result = Array(out)
    times = [(@elapsed sweep(args)) for _ in 1:5]
    full_s = @elapsed begin
        sweep(upload())
        copyto!(result,out)
        KernelAbstractions.synchronize(backend)
    end
    all(isfinite,result) || error("Nonfinite intensity")
    delta = abs.(result.*source.-reference)
    scale = maximum(abs,reference;dims=(1,3))
    peak = maximum(delta;dims=(1,3))
    per_line = [peak[j]/scale[j] for j in eachindex(scale) if scale[j]>0]
    println((;times,full_s,l1=sum(delta)/sum(abs,reference),max_line=maximum(per_line),
             lost=count(i->reference[i]!=0 && result[i]==0,eachindex(result))))
    return result.*source
end

function pipeline(data,kernel,out,backend)
    scaled,source = normalize_inputs(data)
    args = map(x->MtlArray(Float32.(x)),values(scaled))
    kernel(out,args...,size(out,3);ndrange=size(out))
    KernelAbstractions.synchronize(backend)
    Array(out).*source
end

function bench(input)
    (;data,reference,elapsed,sha) = deserialize(input)
    println((;sha,dims=size(reference),cpu_s=elapsed,metal=pkgversion(Metal),ka=pkgversion(KernelAbstractions)))
    trial(data,1.0,reference,"raw")
    scaled,source = normalize_inputs(data)
    prep_s = @elapsed scaled,source = normalize_inputs(data)
    println((;prep_s))
    check = trial(scaled,source,reference,"scaled")
    out = Metal.zeros(Float32,size(reference)...)
    backend = get_backend(out)
    kernel = trace_rays!(backend,(32,4,1))
    for i in 0:3
        timing = @timed pipeline(data,kernel,out,backend)
        isequal(check,timing.value) || error("Pipeline did not reproduce")
        i>0 && println((;i,pipeline_s=timing.time,host_bytes=timing.bytes))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && bench(only(ARGS))
