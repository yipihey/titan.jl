# Capture unnormalized J and H in a separate copy of the pinned sweep.
# The production angular function and all its derivatives remain unchanged.
function install_formal_guess()
    file=joinpath(pkgdir(Titan),"src","radiation","BezierVEF.jl")
    @assert Experiment.digest(file)=="43d9edc96a1b054166053dc547044707a21056764af0443f907429abd434fd0c"
    text=read(file,String)
    a=first(findfirst("function bezier_eddfac!(",text))
    body=text[a:last(findnext("\nend\n",text,a))]
    energy="Kt = K_l + I_out / 3.0"
    flux="h_edd[j_if] ="
    @assert count(energy,body)==count(flux,body)==1
    Base.include_string(Titan.BezierVEF,replace(body,
        "function bezier_eddfac!("=>"function lw_initial_moments!(J,H,",
        energy=>"J[k] = Jt\n            "*energy,
        flux=>"H[j_if] = H_l\n            "*flux),file)
end

function formal_guess(st,x,cfg,bc,L,mode)
    lw_rows(st,x,cfg,bc,L)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert first(st.r)==0 && bc.rad_inner==:reflect && bc.rad_outer==:cmb
    @assert cfg.radiation.t_cmb==54.5 && cfg.mesh.mode==:eulerian
    n=st.nz
    if mode=="matched"
        coeff=[moment_coeff(w,k) for k in 1:n]
    else
        @assert mode=="original"
        coeff=[_angular_coefficients(w.dθ[k],w.Tθ[k],w.Eθ[3,k],w.chi_m[3,k],
                    w.kap_P[3,k],w.emiss[3,k],w.sig_s_m[3,k],nothing) for k in 1:n]
    end
    # In this band the incident background rounds to zero. At the
    # origin the symmetry boundary fixes H exactly.
    J,H=fill(NaN,n),fill(NaN,n+1)
    H[1]=0.
    f,h=similar(J),similar(H)
    g=Titan.BezierVEF.lw_initial_moments!(J,H,f,h,w.rθ,first.(coeff),last.(coeff);
                      inner_reflect=true,outer_reflect=false,spherical=true)
    @assert f==w.f_edd[3,:] && h==w.h_edd[3,:] && g.g_out==w.g_out[3]
    @assert all(t->0<t<Inf,J) && all(isfinite,H)
    (;E=4π.*J./C_LIGHT,F=4π.*H,h)
end
