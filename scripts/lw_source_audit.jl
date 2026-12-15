# Offline angular sensitivity at recorded states. Do not use the net
# line term as an emissivity in evolution. Absorption and emission
# must be separated before adopting a modified physical closure.
include("lw_chords.jl")

function source_sweep(r,ext,S)
    f,h=similar(S),similar(r)
    g=bezier_eddfac!(f,h,r,ext,S;inner_reflect=true,outer_reflect=false,spherical=true)
    low=LWChords.moments(r,ext,S,8)
    high=LWChords.moments(r,ext,S,16)
    (;f,h,g=g.g_out,low,high)
end

function measure_source(x,cfg,bc,solve,path)
    replay_rays(x)
    st=x.st
    L=Experiment.check_layout(st,cfg)
    initial=lw_rows(st,x,cfg,bc,L)
    @assert x.rows==initial.rows && bc.rad_inner==:reflect && bc.rad_outer==:cmb
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    r=copy(w.rθ)
    n=st.nz
    @assert first(r)==0 && r==st.r && cfg.radiation.t_cmb==54.5
    rho=w.dθ
    E=w.Eθ[3,:]
    line=w.Λ_line[3,:]
    @assert all(>(0),line)
    coeff=[_angular_coefficients(rho[k],w.Tθ[k],E[k],w.chi_m[3,k],w.kap_P[3,k],
                                w.emiss[3,k],w.sig_s_m[3,k],nothing) for k in 1:n]
    ext,source=first.(coeff),last.(coeff)
    norm=rho.*(w.kap_P[3,:].+w.sig_s_m[3,:])
    emission=rho.*w.emiss[3,:]
    scattering=rho.*w.sig_s_m[3,:].*C_LIGHT.*E
    @assert all(isapprox.(4π.*norm.*source,emission.+scattering;rtol=8eps()))
    a=source_sweep(r,ext,source)
    @assert a.f==w.f_edd[3,:] && a.h==w.h_edd[3,:] && a.g==w.g_out[3]
    # Positive in these four cases. Replace only the source numerator
    # for this diagnostic, with the same transport extinction.
    b=source_sweep(r,ext,source.+line./(4π.*norm))
    # For the same extinction and prescribed radiation energy there
    # is a unique isotropic source reproducing the material exchange
    # in the zeroth moment. Only test it when nonnegative everywhere.
    absorption=rho.*w.kap_E[3,:]
    material=emission.+line.-C_LIGHT.*absorption.*E
    balanced=(C_LIGHT.*E.+material./ext)./(4π)
    @assert all(>(0),balanced)
    c=source_sweep(r,ext,balanced)
    for k in 1:n
        j=k+1
        Experiment.append_row(path,(;step=st.step+1,solve,x.theta,k,r=r[j],volume=w.dVθ[k],
            E=E[k],line=line[k],emission=emission[k],scattering=scattering[k],norm=norm[k],
            extinction=ext[k],source=source[k],h=a.h[j],chord=a.high.h[k],coarse=a.low.h[k],
            angular_E=4π*a.high.J[j]/C_LIGHT,angular_F=4π*a.high.H[j],
            plus=b.h[j],plus_chord=b.high.h[k],plus_coarse=b.low.h[k],
            plus_E=4π*b.high.J[j]/C_LIGHT,plus_F=4π*b.high.H[j],
            absorption=absorption[k],material=material[k],balanced=balanced[k],
            consistent=c.h[j],consistent_chord=c.high.h[k],consistent_coarse=c.low.h[k],
            consistent_E=4π*c.high.J[j]/C_LIGHT,consistent_F=4π*c.high.H[j]))
    end
end

function source_audit(lit,root,pin,trace,path,steps)
    @assert !ispath(path) && BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    for k in steps
        dir=joinpath(trace,string(k))
        for row in readlines(joinpath(dir,"angular.csv"))[end-1:end]
            solve=parse(Int,split(row,',')[2])
            x=deserialize(joinpath(dir,"stage-$solve.jls"))
            @assert x.st.step+1==k && last(split(row,','))=="true"
            measure_source(x,cfg,bc,solve,path)
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end
