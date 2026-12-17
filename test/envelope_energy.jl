# Fixed 101-shell Run 93 step 245. Read raw residuals from successful
# H2 stages without recomputing a transfer or altering the solver state.
include("native_surface_window.jl")
using Titan.Trbdf2: GAMMA, C2
using Titan.Residuals: idx_E, compute_scales, state_lyman_cols, eval_eos
using Titan.MeshMotion: zone_volume

function record_gas(dir,before,stage,st,cfg,L,lines,res)
    @assert st.nz==101 && L.ng==6 && L.ny==st.nnuc && L.ns==st.nspecies
    file=joinpath(dir,"thermal.csv")
    fresh=!isfile(file)
    open(file,"a") do io
        fresh && println(io,"step,part,k,combined,temperature,mass_rate,rho,T,mass,e,cs,volume")
        for (part,s,rows,h) in ((1,stage,lines.midpoint_rows,GAMMA*res.dt_used),
                               (2,st,lines.endpoint_rows,C2*res.dt_used))
            scales=compute_scales(s,cfg;dt=h)
            H,He,He1=state_lyman_cols(s,cfg)
            for k in 1:s.nz
                off=(k-1)*L.neqn
                r,R=s.r[k],s.r[k+1]
                volume=zone_volume(r,R,true)
                _,e,cs=eval_eos(s.rho[k],s.T[k],cfg;Y_nuc=view(s.Y_nuc,:,k),
                    x_chem=view(s.x_chem,:,k),E_g=view(s.E,:,k),dr=R-r,
                    N_col_H=H[k],N_col_He1=He[k],N_col_He2=He1[k])
                println(io,join((st.step,part,k,Int(scales.rad_therm[k]),rows[off+L.it],
                    rows[off+L.id],s.rho[k],s.T[k],s.rho[k]*volume,e,cs,volume),','))
            end
        end
    end
end

# Restore only the former row selection in this observer process.
function original_selection()
    file=joinpath(pkgdir(Titan),"src/solver/ThermalClosure.jl")
    @assert Experiment.digest(file)=="3781736b3a87e0f8407e20d9e3f8bea76990de595ab46bed8eaad3fd6e7c58dc"
    source=read(file,String)
    start=first(findfirst("function _thermal_proposal!",source))
    finish=first(findfirst("function _radiation_residual_sum",source))
    method=source[start:prevind(source,finish)]
    condition="if !combined[k] && _gas_row_closed(rows[(k-1)*L.neqn+L.it],dm[k],cs[k],dt,tol)"
    @assert count(condition,method)==1
    Base.include_string(Titan.Trbdf2,replace(method,condition=>"if !combined[k]"),file)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    method,lit,root,out=ARGS
    @assert method in ("aligned","direct")
    method=="aligned" && original_selection()
    Base.invokelatest(refine_window,lit,root,out,244,245,45,[8];
        control=false,radiation_budget=true,observe_step=record_gas)
end
