# Offline H2 predictor only. Stack the Metal environment after the solver project.
include("graded_ray_input.jl")
include("graded_ray_metal.jl")
import Titan.H2Lines: _formal!

# One ray and transition per worker. Only this worker uses its intensity
# history. Both legs contribute to the same annular volume fraction.
@kernel function moments!(B,J,I,weights,profile,path,alpha,eta,chi,emission,bg,nz,nb,offset)
    l,i = @index(Global,NTuple)
    first_shell = offset+i
    @inbounds begin
        for b in 1:nb
            I[l,i,b] = bg[l]
        end
        for leg in 1:2
            k = leg==1 ? nz : first_shell
            for _ in first_shell:nz
                ds = path[k,i]
                c = chi[l,k]*ds
                S = emission[l,k]*ds
                beta = je = 0f0
                for b in 1:nb
                    phi = profile[b,k,i,leg]
                    a = alpha[l,k]*(phi*ds)
                    j = eta[l,k]*(phi*ds)
                    e,q,w = mtl_moments(a+c)
                    incident = I[l,i,b]
                    I[l,i,b] = incident*e+(j+S)*q
                    ext = incident*q+S*w
                    wt = weights[b]*phi
                    beta += a>0 ? wt*(q+c*w) : wt
                    je += wt*(a>0 ? ext : ext+j*w)
                end
                B[l,i,k] = leg==1 ? beta : B[l,i,k]+beta
                J[l,i,k] = leg==1 ? je : J[l,i,k]+je
                k += leg==1 ? -1 : 1
            end
        end
    end
end

function workspace(nt,nz,nb,nr=min(nz,32))
    1<=nr<=nz || throw(ArgumentError("Invalid number of rays per batch"))
    profile = Array{Float64}(undef,nb,nz,nr,2)
    path = Matrix{Float64}(undef,nz,nr)
    host = (;profile=similar(profile,Float32),path=similar(path,Float32),
            alpha=Matrix{Float32}(undef,nt,nz),eta=Matrix{Float32}(undef,nt,nz),
            chi=Matrix{Float32}(undef,nt,nz),emission=Matrix{Float32}(undef,nt,nz),
            bg=Vector{Float32}(undef,nt),weights=Vector{Float32}(undef,nb))
    device = map(x->MtlArray{Float32}(undef,size(x)...),host)
    # Each inward leg writes every entry that the return leg reads.
    B = MtlArray{Float32}(undef,nt,nr,nz)
    J = similar(B)
    I = MtlArray{Float32}(undef,nt,nr,nb)
    beta = Array{Float32}(undef,nt,nr,nz)
    (;B,J,I,beta,je=similar(beta),host,device,profile,path)
end

# Use the same normalization across all batches. A sampled Gaussian
# on a sorted grid peaks at one of the two bins bracketing its center.
function profile_peak(grid,rays)
    peak = 0.0
    for ray in rays, k in ray.first:length(grid.widths), leg in 1:2
        center = (leg==1 ? -1 : 1)*ray.shift[k]
        b = searchsortedfirst(grid.v,center)
        for j in max(1,b-1):min(length(grid.v),b)
            peak = max(peak,ray_profile(grid,ray,k,leg,j))
        end
    end
    peak>0 || error("Empty line profiles")
    peak
end

# Single-process diagnostic. Reuse only storage and rewrite every input.
const storage = Ref{Any}(nothing)
function predict!(buf,ws,coeff,rays,grid,spectrum,volume)
    nz,nt,nb = ws.nz,ws.ntrans,length(grid.v)
    length(rays)==nz && all(i->rays[i].first==i,1:nz) || error("Expected one ray per shell")
    (;B,J,I,beta,je,host,device,profile,path) = buf
    L,P = maximum(ray->maximum(ray.path),rays),profile_peak(grid,rays)
    source = intensity_units((;eta=coeff.η,emission=spectrum.jν,bg=coeff.bg),L,P)
    host.alpha .= coeff.α.*(L*P)
    host.eta .= coeff.η.*(L*P)./source
    host.chi .= spectrum.χ.*L
    host.emission .= spectrum.jν.*L./source
    host.bg .= coeff.bg./source
    host.weights .= grid.weights.*P
    for key in (:alpha,:eta,:chi,:emission,:bg,:weights)
        copyto!(device[key],host[key])
    end
    backend = get_backend(B)
    fill!(ws.β_eff,0)
    fill!(ws.J_eff,0)
    nr = size(I,2)
    for offset in 0:nr:nz-1
        count = min(nr,nz-offset)
        batch = view(rays,offset+1:offset+count)
        ray_geometry!(profile,path,grid,batch)
        host.profile .= profile./P
        host.path .= path./L
        copyto!(device.profile,host.profile)
        copyto!(device.path,host.path)
        moments!(backend,(32,4))(B,J,I,device.weights,device.profile,device.path,
            device.alpha,device.eta,device.chi,device.emission,device.bg,nz,nb,offset;ndrange=(nt,count))
        KernelAbstractions.synchronize(backend)
        copyto!(beta,B)
        copyto!(je,J)
        for k in offset+1:nz, i in 1:min(count,k-offset)
            frac = batch[i].area*path[k,i]/volume[k]
            for l in 1:nt
                ws.β_eff[l,k] += frac*beta[l,i,k]
                ws.J_eff[l,k] += frac*je[l,i,k]*source[l]
            end
        end
    end
    all(isfinite,ws.β_eff) && all(isfinite,ws.J_eff) || error("Invalid predictor")
end

const remaining = Ref(0)
struct NeedsCPU <: Exception end
const cpu_passes = Ref(0)
const gpu_seconds = Ref(0.0)
function _formal!(ws::HL.H2ALIWorkspace,coeff,model,rays,grid,spectrum::HL.SpectralContinuum,
                  volume,scratch,diagnostics::Bool)
    if !diagnostics && remaining[]>0
        remaining[] -= 1
        dims = (ws.ntrans,ws.nz,length(grid.v))
        if isnothing(storage[]) || size(storage[].I,1)!=ws.ntrans ||
           size(storage[].I,3)!=length(grid.v) || size(storage[].B,3)!=ws.nz
            storage[] = workspace(dims...)
        end
        gpu_seconds[] += @elapsed predict!(storage[],ws,coeff,rays,grid,spectrum,volume)
        return
    end
    if diagnostics
        cpu_passes[]>0 || throw(NeedsCPU())
    else
        cpu_passes[] += 1
    end
    invoke(_formal!,Tuple{Vararg{Any,9}},ws,coeff,model,rays,grid,spectrum,volume,scratch,diagnostics)
end

# Repeat the collision sum at fixed populations and downward rates with
# extra precision. This tests cancellation, not the rate data themselves.
function collision_audit(ws,tables,x,k)
    T = x.T[k]
    nH,nH2,nHe,nHp,_ = x.n
    model = tables.model
    levels = model.levels
    p = view(ws.pops,:,k)
    Q = zeros(length(p),length(p))
    HL.downward!(Q,tables,T,nH[k],nH2[k],nHe[k],nHp[k],HL._ortho(p,model))
    setprecision(256) do
        net = gross = BigFloat(0)
        for u in 2:length(p), l in 1:u-1
            Q[u,l]>0 || continue
            energy = BigFloat(levels[u].E_erg)-levels[l].E_erg
            ratio = BigFloat(levels[u].g)/levels[l].g
            up = p[l]*ratio*exp(-energy/(BigFloat(HL.K_BOLTZ)*T))
            net += energy*Q[u,l]*(up-p[u])
            gross += energy*Q[u,l]*(up+p[u])
        end
        (;net=Float64(net*nH2[k]),gross=Float64(gross*nH2[k]))
    end
end

function benchmark(lit,root,out,steps...)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for step in parse.(Int,steps)
        input = inputs(root,step,tables,lit)
        ref = runner(HL,tables,input)
        trial = runner(HL,tables,input)
        for (label,n) in (("warm_cpu",0),("warm_gpu",1),("control",0),("one",1),("two",2))
            remaining[],cpu_passes[],gpu_seconds[] = n,0,0.0
            run = n==0 ? ref.run : trial.run
            t = @timed run()
            stats = t.value
            stats.converged && remaining[]==0 && stats.niters==n+cpu_passes[] || error("Iteration mismatch")
            bits(ref.ws.pops)==bits(input.st.h2_pops) || error("Reference mismatch")
            row = (;step,label,sha=input.sha,n,cpu=cpu_passes[],stats.niters,stats.max_dp,
                   wall_s=t.time,compile_s=t.compile_time,gpu_s=gpu_seconds[],bytes=t.bytes)
            Experiment.append_row(joinpath(out,"work.csv"),row)
            println(row)
            flush(stdout)
            n==0 && continue
            r = input.x.r
            dv = [Titan.MeshMotion.zone_volume(r[i],r[i+1],true) for i in 1:input.st.nz]
            k = argmax(abs.(trial.ws.Λ_coll.-ref.ws.Λ_coll))
            for (kind,ws) in (("cpu",ref.ws),("metal",trial.ws))
                high = collision_audit(ws,tables,input.x,k)
                Experiment.append_row(joinpath(out,"collision.csv"),
                    (;step,label,kind,k,gas=ws.Λ_net[k],coll=ws.Λ_coll[k],high.net,high.gross))
            end
            for name in FIELDS
                x,y = getproperty(ref.ws,name),getproperty(trial.ws,name)
                delta = abs.(x.-y)
                shell = name in (:Λ_net,:Λ_coll,:Λ_cont) ?
                    sum(delta.*dv)/sum(abs,x.*dv) : missing
                Experiment.append_row(joinpath(out,"fields.csv"),
                    (;step,label,name,identical=bits(x)==bits(y),peak=maximum(delta),
                      l1=sum(delta)/sum(abs,x),shell))
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && benchmark(ARGS...)
