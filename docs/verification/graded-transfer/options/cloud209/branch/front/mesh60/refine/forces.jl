# Re-evaluate the endpoint, including H2 transfer, with the original solver.
include(abspath("scripts/graded_line_interval.jl"))
using Titan.ExplorerFrame: explorer_frame
using Titan.StellarDiagnostics: surfaces
using Titan.MeshMotion: zone_volume

function forces(lit,fine,formation,shock,out)
    ispath(out) && error("Choose a new output path")
    (;cfg,bc) = Experiment.restore(fine)
    tables = replay_tables(lit,cfg)
    for (event,ref,trial,folder) in (("flag",629,641,formation),("shock",698,711,shock))
        for (label,step,path) in (("reference",ref,joinpath(fine,"ck",@sprintf("ck_%09d.h5",ref))),
                                  ("trial",trial,joinpath(folder,"step-$trial.h5")))
            s,c = load_checkpoint(path)
            @assert s.step==step && c==cfg && s.r[1]==0
            q = surfaces(s,c)
            @assert q.has_protostar && (isfinite(q.R_accretion_shock)==(event=="shock"))
            sink = Dict{Symbol,Any}()
            lines = H2Coupling(tables,s.nz)
            explorer_frame(s,cfg;bc,lines,sink)
            f = sink[:momentum]
            dm = [s.rho[k]*zone_volume(s.r[k],s.r[k+1],true) for k in 1:s.nz]
            for j in 2:s.nz
                k = j-1
                row = (;event,label,step,j,core=q.j_hydrostatic,surface=q.j_surface,
                       radius=s.r[j],mass=(dm[k]+dm[j])/2,u=s.u[j],
                       gravity=f.gravity[k],pressure=f.pressure[k],radiation=f.radiation[k],
                       viscosity=f.viscosity[k],advection=f.advection[k],net=f.net[k])
                Experiment.append_row(out,row)
            end
            println(event," ",label," ",step)
            flush(stdout)
        end
    end
end
forces(ARGS...)
