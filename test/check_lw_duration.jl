# Verify independent 1, 2 and 4 part evolutions at an identical clock.
# Use the endpoint angular equation only where the thin tie has unit weight.
include("check_stream_energy.jl")
using Titan.Residuals: _resid_ws

function endpoint_lw(out,mode,st,cfg,bc)
    faces=thin_faces(st,cfg,bc;groups=3:3)
    L=EqLayout(cfg)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert first(faces).face==2 && all(f->f.bath==0,faces)
    @assert st.E[3,:]==w.Eθ[3,:] && w.rθ==st.r
    for a in faces
        j=a.face
        k=j-1
        area=face_area(st.r[j],true)
        material=w.dθ[k]*(w.emiss[3,k]-C_LIGHT*w.kap_E[3,k]*a.left)+w.Λ_line[3,k]
        Experiment.append_row(joinpath(out,"thin.csv"),
            (;mode,st.step,st.time,st.time_lo,st.dt,k,r=st.r[j],T=st.T[k],
              rho=st.rho[k],xH2=st.x_chem[I_H2,k],a.left,a.right,a.h,a.tau,
              a.flux,target=C_LIGHT*a.target,a.relative,power=area*C_LIGHT*a.defect,
              volume=w.dVθ[k],material))
    end
end

function compare_durations(lit,root,pin,schedule,series,out,step,half,quarter)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    k=parse(Int,step)
    seed=native_trial(series,k-1,base)
    geo=Rays.geometry(seed.st.r)
    line=only(filter(s->startswith(s,"$k,"),readlines(joinpath(series,"steps.csv"))))
    mkdir(out)
    endpoint_lw(out,:seed,seed.st,cfg,bc)
    function inspect(mode,path,c,n)
        item=inspect_path(out,k,mode,path,c,seed,geo,n)
        for j=k:k+n-1
            st=j==k+n-1 ? item.state.st : native_trial(path,j,c).st
            check_lw(out,j,mode,st,cfg,bc)
            endpoint_lw(out,mode,st,cfg,bc)
        end
        item
    end
    function refined(mode,path,parts)
        c,n=subdivision(base,seed,path,k,parts,line)
        inspect(mode,path,c,n)
    end
    a=inspect(:original,series,base,1)
    b=refined(:half,half,2)
    c=refined(:quarter,quarter,4)
    matched(out,k,:original,a,:half,b)
    matched(out,k,:original,a,:quarter,c)
    matched(out,k,:half,b,:quarter,c)
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT STEP HALF QUARTER")
    compare_durations(ARGS...)
end
