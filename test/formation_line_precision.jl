# Offline reassembly only. Rerun the atoms in full to access individual
# populations. Keep the molecular part of group 1 and all rate equations.
include("formation_exchange.jl")
include("../scripts/cloud_gas_rows.jl")
include("atomic_replay.jl")
include("atomic_products.jl")

function precise_lines!(w,st,old,cfg,sink,θ)
    @assert eltype(w.En)==Float64 && cfg.microphysics.include_h2_ali
    original = sink[:original] = copy(w.Λ_line)
    rounded = sink[:rounded] = copy(w.Λ_line)
    for k in 1:st.nz
        x,E = atomic_inputs(w,st,cfg,sink,k,θ)
        r = atom_solution(x,E,cfg.radiation.edges_ev)
        for g in 1:2
            raw = r.H.Λ_bb_g[g]+r.He1.Λ_bb_g[g]+r.He2.Λ_bb_g[g]
            @assert raw==w.cr_trips[k].H.Λ_bb_g[g]+w.cr_trips[k].He1.Λ_bb_g[g]+w.cr_trips[k].He2.Λ_bb_g[g]
            @assert g==1 || raw==original[g,k]
            energy = _Wide(w.En[g,k],w.E_lo[g,k])
            if θ==0.5
                energy = (energy+_Wide(old.E[g,k],old.ir.energy_lo[g,k]))*0.5
            else
                @assert θ==1.
            end
            # Only the atomic part changes. Subtract the old atomic power
            # before adding the new one to retain any resolved HD term.
            molecular = original[g,k]-raw
            rounded[g,k] = molecular+atomic_products(x,r,g,E[g],_Wide(E[g]))
            w.Λ_line[g,k] = molecular+atomic_products(x,r,g,E[g],energy)
        end
    end
end

function frozen_pairs(file)
    rows = [parse.(Float64,split(line,',')) for line in readlines(file)[2:end]]
    @assert length(rows)==108
    function replay(path,measure,st,proposal,id,L)
        x = copy(st)
        for row in rows
            n,i,j,k,g = Int.(row[1:5])
            (;n,i,j)==id || continue
            high,low = row[6:7]
            x.E[g,k],x.E_lo[g,k] = high,low
            s = measure(x)
            w = _resid_ws(Float64,x.nz,L.ng,L.ns,x.nnuc)
            scale = -w.dVn[k]
            original = scale*s[:original][g,k]
            @assert original==row[10]
            Experiment.append_row(path,(;id...,k,g,high,low,gain=s[:gain][g,k],
                transport=s[:transport][g,k],line_gain=scale*w.Λ_line[g,k],
                original,rounded=scale*s[:rounded][g,k]))
            x.E[g,k],x.E_lo[g,k] = st.E[g,k],st.E_lo[g,k]
        end
        @assert isequal(x,st)
    end
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
install_reader()
marker = "line_loss = if old.lines !== nothing"
hook = "Main.precise_lines!(rws,st,old,cfg,diag_out,θ)\n    "
observe_energy(extra=[marker=>hook*marker])
Base.invokelatest(probe,ARGS[1:4]...;pairs=frozen_pairs(ARGS[5]))
