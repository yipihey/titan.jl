# Replay a fixed gas profile with the coupled solver's own continuum.
# julia --project=SOLVER scripts/line_refinement.jl TABLES RUN PIN OUT STEP [...]
include("compare_h2_sweeps.jl")
include("verified_cloud.jl")
using Titan.H2Lines: solve_h2_ali!, H2ALIWorkspace
using Titan.MeshMotion: zone_volume

function refine_lines(tables,dir,step,root,out)
    (;x,spectrum,st) = inputs(dir,step,tables,root)
    volume = [zone_volume(x.r[i],x.r[i+1],true) for i in eachindex(x.T)]
    base = nothing
    for (angle,sampling) in ((1,2),(1,4),(2,2),(2,4),(4,8))
        ws = H2ALIWorkspace(st.nz,tables.model)
        result = solve_h2_ali!(ws,x.r,x.T,x.n...,spectrum;u=x.u,T_cmb=x.T_cmb,tables,
                               tol=1e-12,rays_per_shell=angle,samples_per_width=sampling)
        result.converged || error("Unconverged transfer at $step, $angle, $sampling")
        loss = (ws.Λ_net .- ws.Λ_cont) .* volume
        if base === nothing
            if !isequal(st.h2_pops,ws.pops)
                err = findmax(abs.(st.h2_pops .- ws.pops))
                error("Archived populations differ at $step, maximum absolute difference $err")
            end
            base = loss
        end
        scale = sum(abs,loss)
        scale > 0 && isfinite(scale) || error("No finite power at $step")
        row = (;step,angle,sampling,result.bins,result.rays,result.niters,result.max_dp,
               escape=last(ws.luminosity),returned=sum(ws.Λ_cont .* volume),
               centre=loss[1]/volume[1],peak=argmax(loss),
               closure_l1=sum(abs,loss .- diff(ws.luminosity))/scale,
               change_l1=sum(abs,loss .- base)/sum(abs,base),
               max_pop_change=maximum(abs,ws.pops .- st.h2_pops))
        Experiment.append_row(joinpath(out,"refinement.csv"),row)
        for k in eachindex(volume)
            Experiment.append_row(joinpath(out,"profile.csv"),
                (;step,angle,sampling,zone=k,r_cm=x.r[k+1],volume_cm3=volume[k],
                 loss_erg_s=loss[k],out_erg_s=ws.luminosity[k+1]))
        end
    end
end

function study(root,dir,pin,out,steps)
    verify_cloud_inputs(dir,pin,steps)
    tables = Experiment.H2Inputs.load(root)
    mkdir(out)
    for step in steps
        refine_lines(tables,dir,step,root,out)
    end
    verify_cloud_inputs(dir,pin,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected TABLES RUN PIN OUT STEP [...]")
    study(ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
