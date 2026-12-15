# Fixed-gas H₂ transport with the same four equal-area impact intervals
# per parent shell. Refine the velocity integral and populations radially.
include("line_refinement.jl")
using Titan.H2Lines: SpectralContinuum
using LinearAlgebra: BLAS

function subdivide(x,spectrum,parts)
    parts in (1,2,4) || error("Expected a divisor of four")
    n=length(x.T)
    r,u=zeros(n*parts+1),zeros(n*parts+1)
    x.r[1]==x.u[1]==0. || error("Require a regular origin")
    for k in 1:n
        lo,hi=x.r[k],x.r[k+1]
        area=(hi-lo)*(hi+lo)
        for i in 1:parts
            j=(k-1)*parts+i+1
            r[j]=i==parts ? hi : sqrt(lo^2+area*(i/parts))
            u[j]=i==parts ? x.u[k+1] : x.u[k]+(x.u[k+1]-x.u[k])*((r[j]-lo)/(hi-lo))
        end
    end
    all(>(0),diff(r)) && all(isfinite,u) || error("Invalid refined grid")
    parents=repeat(1:n,inner=parts)
    gas=map(v->v[parents],x.n)
    background=SpectralContinuum(spectrum.χ[:,parents],spectrum.jν[:,parents])
    (;r,u,gas,T=x.T[parents],background)
end

function radial_transfer(x,spectrum,tables,parts)
    (;r,u,gas,T,background)=subdivide(x,spectrum,parts)
    work=H2ALIWorkspace(length(T),tables.model)
    result=solve_h2_ali!(work,r,T,gas...,background;u,T_cmb=x.T_cmb,tables,
        tol=1e-12,rays_per_shell=4÷parts,samples_per_width=2)
    result.converged && result.rays==4*length(x.T) || error("Incomplete sweep")
    volume=[zone_volume(r[k],r[k+1],true) for k in eachindex(T)]
    loss=(work.Λ_net.-work.Λ_cont).*volume
    parent(v)=vec(sum(reshape(v,parts,:),dims=1))
    lum=work.luminosity[1:parts:end]
    (;result,loss=parent(loss),volume=parent(volume),lum,
      closure=sum(abs,loss.-diff(work.luminosity))/sum(abs,loss))
end

function radial_study(root,run,pin,out,steps)
    verify_cloud_inputs(run,pin,steps)
    tables=Experiment.H2Inputs.load(root)
    mkdir(out)
    for step in steps
        (;x,spectrum)=inputs(run,step,tables,root)
        for parts in (1,2,4)
            (;result,loss,volume,lum,closure)=radial_transfer(x,spectrum,tables,parts)
            for k in eachindex(loss)
                Experiment.append_row(joinpath(out,"shells.csv"),
                    (;step,parts,k,r=x.r[k+1],volume=volume[k],loss=loss[k],power=lum[k+1]))
            end
            Experiment.append_row(joinpath(out,"sweeps.csv"),
                (;step,parts,result.bins,result.rays,result.niters,result.max_dp,escape=last(lum),closure))
        end
    end
    verify_cloud_inputs(run,pin,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected TABLES RUN PIN OUT STEP [...]")
    Threads.nthreads()==BLAS.get_num_threads()==1 || error("Use one thread")
    radial_study(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
