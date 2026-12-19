# Re-evaluate the two pressure terms on the saved cloud states.
# Faces 1, 16 and 31 were the first faces of the three nested grids.
using Titan, LinearAlgebra
using Titan.Residuals: build_old_stage
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))

function pressure_row(st,old,j,case)
    p=old.p_gas[j]+old.P_turb[j]
    q=old.p_gas[j+1]+old.P_turb[j+1]
    @assert 0<p<Inf && 0<q<Inf
    dual=(old.dm[j]+old.dm[j+1])/2
    r=st.r[j+1]
    area=4π*r^2
    (;case,step=st.step,j,r,dual,p,q,
        pressure=area*(p-q)/dual,spacing=area*max(eps(p),eps(q))/dual)
end

function sample_pressure(out,case,root,pin)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    for line in eachline(joinpath(pin,"prefix.sha256"))
        hash,file=split(line,"  ")
        path=joinpath(root,file)
        @assert Experiment.digest(path)==hash
        startswith(file,"ck/") || continue
        st,cfg=Experiment.load_checkpoint(path)
        @assert st.nz==101 && st.r[1]==0 && st.step>=65
        old=build_old_stage(st,cfg)
        for j in 1:31
            Experiment.append_row(out,pressure_row(st,old,j,case))
        end
    end
end

function main(out,audits,roots...)
    @assert length(roots)==3 && !ispath(out)
    for (name,r) in zip(("angular","checked","original"),roots)
        sample_pressure(out,name,r,joinpath(audits,name,"pin"))
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS...)
end
