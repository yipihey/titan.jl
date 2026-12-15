# Diagnostic only. Re-evaluate restricted group equations with the
# angular source obtained from the *same* zeroth-moment exchange.
# No material solves, angular history updates or checkpoints.
using SHA, Serialization, LinearAlgebra
if abspath(PROGRAM_FILE)==(@__FILE__)
    include("lw_diagnostic_setup.jl")
    include("stream_lw_midpoint.jl")
end

function moment_coeff(w,k)
    rho=w.dθ[k]
    E=w.Eθ[3,k]
    ext=rho*w.chi_m[3,k]
    q=rho*w.emiss[3,k]+w.Λ_line[3,k]-C_LIGHT*(rho*w.kap_E[3,k])*E
    @assert value(ext)>0 && value(E)>0
    S=(C_LIGHT*E+q/ext)/(4π)
    @assert 0<value(S)<Inf
    ext,S
end

function adjust_moments(body)
    frozen="chi_vf_m[k, g], sf_gf_m[k, g] = _angular_coefficients("
    live="chi_vol[k], sf_g[k] = _angular_coefficients("
    count(frozen,body)==count(live,body)==1 || error("Review angular calls")
    replace(body,
        frozen=>"if g==3\n chi_vf_m[k,g],sf_gf_m[k,g]=map(value,Main.moment_coeff(rws,k))\n continue\n end\n"*frozen,
        live=>"if g==3\n chi_vol[k],sf_g[k]=Main.moment_coeff(rws,k)\n continue\n end\n"*live)
end

function install_moment_test(root)
    file=joinpath(@__DIR__,"cloud_ir_coupled.jl")
    @assert Experiment.digest(file)=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
    src=read(file,String)
    body=src[first(findfirst("function use_ray_rows!",src)):first(findfirst("if ARGS==",src))-1]
    @assert count("replace(body,",body)==1
    Base.include_string(Main,replace(body,"function use_ray_rows!"=>"function moment_rows!",
                                     "replace(body,"=>"replace(adjust_moments(body),"),file)
    Base.invokelatest(()->moment_rows!(root))
end

function moment_test(lit,root,pin,trace,out,steps)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    mkdir(out)
    for k in steps
        dir=joinpath(trace,string(k))
        mid=nothing
        for row in readlines(joinpath(dir,"angular.csv"))[end-1:end]
            solve=parse(Int,split(row,',')[2])
            x=deserialize(joinpath(dir,"stage-$solve.jls"))
            @assert x.st.step+1==k && last(split(row,','))=="true"
            replay_rays(x)
            L=Experiment.check_layout(x.st,cfg)
            lw_rows(x.st,x,cfg,bc,L)
            w=_resid_ws(Float64,x.st.nz,L.ng,L.ns,x.st.nnuc)
            for i in 1:x.st.nz
                Experiment.append_row(joinpath(out,"initial.csv"),
                    (;step=k,solve,i,h=w.h_edd[3,i+1],E=w.Eθ[3,i],S=last(moment_coeff(w,i))))
            end
            if x.theta==0.5
                y,shift=shifted_stage(x,cfg)
                mid=x.st
                start=nothing
            else
                @assert x.theta==1
                y=(;x.st,x.old,x.grid,x.dt,x.theta)
                shift=zeros(x.st.nz)
                start=mid
            end
            result=lw_probe(y,cfg,bc,solve,mkdir(joinpath(out,"$k-$solve")),8,false;mid=start)
            for i in 1:x.st.nz
                Experiment.append_row(joinpath(out,"final.csv"),
                    (;step=k,solve,i,E=result.st.E[3,i]-shift[i],F=result.st.F[3,i+1],result.entry.status))
            end
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    install_moment_test(ARGS[2])
    Base.invokelatest(moment_test,ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
