include(joinpath(pwd(),"scripts","trace_flux.jl"))
function audit(path,file)
    (;st,old,sc,cfg,bc,L,dt,θ,it,attempt,u_grid_prescribed,raw,mask,R,ω,merit0) = deserialize(path)
    p = Titan.Residuals.precomp_nuc_eos(st,old,cfg,θ)
    Jv = similar(raw)
    Titan.NewtonKrylov.jv_ad!(Jv,raw,st,old,sc,cfg,bc,L,dt,θ;u_grid_prescribed,eos_nuc_pre=p,lresp_mode=3)
    for i in sort(findall(mask);by=i->-abs(ω[i]*(R[i]+Jv[i])))
        k = cld(i,L.neqn)
        e = equation(L,i)
        isE = e == "E3"
        row = (;it,attempt,k,e,energy=isE ? st.E[3,k] : missing,
            old_energy=isE ? old.E_vol[3,k]/old.dV[k] : missing,
            R=R[i],weight=ω[i],res=R[i]*ω[i],tangent=Jv[i]*ω[i],predicted=(R[i]+Jv[i])*ω[i],merit0)
        Experiment.append_row(file,row)
    end
end
dir,file = ARGS
ispath(file) && error("Expected new output")
foreach(p->audit(p,file),filter(p->endswith(p,".jls"),readdir(dir;join=true)))
