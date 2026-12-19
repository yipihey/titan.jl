using Titan
include(joinpath(pwd(),"scripts/experiment.jl"))
function instrument()
    raw=read(joinpath(pwd(),"src/opacity/MultigroupOpacity.jl"),String)
    source=raw[first(findfirst("function eval_multigroup_opacity!(",raw)):first(findfirst("\nexport ",raw))-1]
    term="""
        if T === Float64 && g == pt.g_ir && Tgas < 82.0
            println((;Tgas,ρ,ne,nH,T_spec,κTh_g,κP_g,κ_bf_cr,crH=cr.H.α_bf_net_g[g]*inv_rho,
                crHe1=cr.He1.α_bf_net_g[g]*inv_rho,crHe2=cr.He2.α_bf_net_g[g]*inv_rho,
                emiss=em_g,κE_g,χR_g))
        end
"""
    Base.include_string(Titan.MultigroupOpacity,replace(source,"        kap_P[g] = κP_g"=>term*"        kap_P[g] = κP_g"))
end
function measure(dir)
    st,cfg,bc=Experiment.restore(dir)
    L=Experiment.check_layout(st,cfg)
    println("step ",st.step)
    for T in [st.T[1],75.,74.,70.,60.,54.5]
        println("central diagnostic input ",T)
        probe=copy(st); probe.T[1]=T
        diag=Titan.Trbdf2._line_snapshot(probe,Titan.Residuals.build_old_stage(probe,cfg),cfg,bc,L,probe.dt_next,1.,nothing)
        println("IR ",diag[:kap_P][1,1])
    end
end
instrument()
measure(ARGS[1])
