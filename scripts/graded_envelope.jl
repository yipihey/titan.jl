# Compare freshly initialized nested clouds before evolution. Run with the
# project that produced the 137-shell control, including its table readers.
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
using Titan
using Titan.Constants: M_SUN, G_NEWTON
using Titan.Gravity: halo_mass
using Titan.Residuals: build_old_stage
using Titan.Trbdf2: H2Coupling, initialize_h2!

const match_mass = 72.48364088190752

function initial(tables,cfg,bc,split,requested)
    core = split==0 ? 1 : 2
    prob = Titan.ABN02.production(:z19;nz=100+core+split,core_cells=core,bisect_log=split,
        cloud_msun=20000.,inner_rsun=0.02316917068133499,support_msun=requested,
        transient_ir=true,matched_ir=true,reconstruct_ir=true,h2_tables=tables,h2_spectrum=:racppk,rtol=0.0003125)
    Experiment.boundary_dict(prob.bc)==Experiment.boundary_dict(bc) || error("Changed reservoir")
    st = Experiment.widen_storage(prob,true,true;atomic_lines=true).st
    lines = H2Coupling(tables,st.nz)
    initialize_h2!(st,cfg,bc,lines)
    st,lines.ws.luminosity[end]
end

function envelope(lit,F,J,out)
    tables = Experiment.H2Inputs.load(lit)
    _,cfg,bc = Experiment.restore(J;exact_runtime=true)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    controls = Dict(0=>F,35=>J)
    mkdir(out)
    base = first(load_checkpoint(joinpath(F,"ck","ck_000000000.h5")))
    anchor = searchsortedfirst(base.m,match_mass*M_SUN)
    for (split,requested) in ((0,match_mass),(35,match_mass),(59,match_mass),(65,match_mass),
                              (100,match_mass),(100,base.m[anchor]/M_SUN))
        st,escape = initial(tables,cfg,bc,split,requested)
        if haskey(controls,split)
            archived,c = load_checkpoint(joinpath(controls[split],"ck","ck_000000000.h5"))
            c==cfg && isequal(archived,st) || error("Changed control at split $split")
        end
        faces = split==0 ? collect(1:102) : [1; [k+1+min(k-2,split) for k in 2:102]]
        st.r[faces]==base.r && st.m[end]==base.m[end] || error("Changed original grid or total mass")
        old = build_old_stage(st,cfg)
        n = searchsortedfirst(st.m,requested*M_SUN)-1
        requested==match_mass || st.r[n+1]==base.r[anchor] || error("Different match radius")
        need = [G_NEWTON*(st.m[i+1]+halo_mass(bc.ext_halo,st.r[i+1]))*
                (old.dm[i]+old.dm[i+1])/(8π*st.r[i+1]^4) for i in 1:n]
        p = old.p_gas
        fraction = (p[1]-p[n+1])/sum(need)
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
