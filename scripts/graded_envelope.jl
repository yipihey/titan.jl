# Compare freshly initialized nested clouds before evolution. Run with the
# project that produced the 137-shell control, including its table readers.
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
using Titan
using Titan.Constants: M_SUN, G_NEWTON
using Titan.Gravity: halo_mass
using Titan.Residuals: build_old_stage
using Titan.Trbdf2: H2Coupling, initialize_h2!

const match_mass = 72.48364088190752

function initial(tables,cfg,bc,split,requested,parts)
    core = split==0 ? 1 : parts
    # Keep the original envelope study runnable on its archived project.
    opts = parts==2 ? (;bisect_log=split) : (;refine_log=(split,parts))
    prob = Titan.ABN02.production(:z19;nz=100+core+(parts-1)*split,core_cells=core,opts...,
        cloud_msun=20000.,inner_rsun=0.02316917068133499,support_msun=requested,
        transient_ir=true,matched_ir=true,reconstruct_ir=true,h2_tables=tables,h2_spectrum=:racppk,rtol=0.0003125)
    Experiment.boundary_dict(prob.bc)==Experiment.boundary_dict(bc) || error("Changed reservoir")
    st = Experiment.widen_storage(prob,true,true;atomic_lines=true).st
    lines = H2Coupling(tables,st.nz)
    initialize_h2!(st,cfg,bc,lines)
    st,lines.ws.luminosity[end]
end

function envelope(lit,F,J,out,quarter=nothing)
    tables = Experiment.H2Inputs.load(lit)
    _,cfg,bc = Experiment.restore(J;exact_runtime=true)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    controls = Dict((0,2)=>F,(35,2)=>J)
    mkdir(out)
    base = first(load_checkpoint(joinpath(F,"ck","ck_000000000.h5")))
    anchor = searchsortedfirst(base.m,match_mass*M_SUN)
    cases = [(0,match_mass,2),(35,match_mass,2)]
    if isnothing(quarter)
        append!(cases,[(59,match_mass,2),(65,match_mass,2),(100,match_mass,2),(100,base.m[anchor]/M_SUN,2)])
    else
        controls[(35,4)] = quarter
        push!(cases,(35,match_mass,4))
    end
    for (split,requested,parts) in cases
        st,escape = initial(tables,cfg,bc,split,requested,parts)
        if haskey(controls,(split,parts))
            archived,c = load_checkpoint(joinpath(controls[(split,parts)],"ck","ck_000000000.h5"))
            c==cfg && isequal(archived,st) || error("Changed control at split $split")
        end
        faces = split==0 ? collect(1:102) : [1+i+min(i,split+1)*(parts-1) for i in 0:101]
        st.r[faces]==base.r && st.m[end]==base.m[end] || error("Changed original grid or total mass")
        old = build_old_stage(st,cfg)
        n = searchsortedfirst(st.m,requested*M_SUN)-1
        requested==match_mass || st.r[n+1]==base.r[anchor] || error("Different match radius")
        need = [G_NEWTON*(st.m[i+1]+halo_mass(bc.ext_halo,st.r[i+1]))*
                (old.dm[i]+old.dm[i+1])/(8π*st.r[i+1]^4) for i in 1:n]
        p = old.p_gas
        fraction = (p[1]-p[n+1])/sum(need)
        if !isnothing(quarter)
            # A tiny error relative to P can still overwhelm the intended
            # pressure difference. Report its absolute acceleration too.
            for i in 1:n
                drop = p[i]-p[i+1]
                area_per_mass = 8π*st.r[i+1]^2/(old.dm[i]+old.dm[i+1])
                Experiment.append_row(joinpath(out,"support.csv"),
                    (;st.nz,i,r_cm=st.r[i+1],drop,weight=need[i],fraction,
                      support=drop/need[i],gravity=area_per_mass*need[i],
                      error_accel=area_per_mass*(drop-fraction*need[i])))
            end
        end
        error_p = maximum(abs.(p[1:n] .- p[2:n+1] .- fraction.*need)./p[1:n])
        dm = st.m[faces].-base.m
        du = st.u[faces].-base.u
        row = (;split,requested,st.nz,n,match_r=st.r[n+1],match_m=st.m[n+1]/M_SUN,
            total_m=st.m[end]/M_SUN,rho=st.rho[1],T=st.T[1],fraction,error_p,
            mass_difference=maximum(abs,dm)/M_SUN,velocity_difference=maximum(abs,du),
            surface_velocity=st.u[end],escape)
        Experiment.append_row(joinpath(out,"initial.csv"),row)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && envelope(ARGS...)
