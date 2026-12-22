# Offline conditioning experiment. Vary endpoint arithmetic only, never the solve.
include("graded_reference.jl")
using Titan.Constants: M_H
using Titan.State: density_tail

function energy_variants(st,cfg)
    cols = state_lyman_cols(st,cfg)
    map(1:st.nz) do k
        (;rho,T,d,Y_nuc) = reference_composition(st,cfg,k)
        u,v = reference_energies(st,cfg,cols,k)(T)
        X,_,doh,_ = R._chem_comp_from_nuc(Float64,rho,cfg,Y_nuc)
        # Restore the reference with three distinct inventories. All use
        # the archived X and D/H convention, including explicit deuterium.
        species = 2*big(d.nH2)+d.nH+d.nHp+d.nD+d.nDp+2*big(d.nHD)
        totals = big(d.nH_tot)+d.nD_tot
        analytic = big(rho)*X*(1+big(doh))/M_H
        dm = (big(rho)+density_tail(st,k))*Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
        shifted(count) = dm*(big(v)+count*E0_H/rho)
        (dm*u,shifted(species),shifted(totals),shifted(analytic))
    end
end

function storage_test(lit,root,inputs,out,steps...)
    replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.include_deuterium || error("Expected explicit deuterium")
    mkdir(out)
    history = Dict{Int,SimState}()
    for step in parse.(Int,steps)
        folder = joinpath(inputs,string(step))
        rows = readlines(joinpath(folder,"ledger.csv"))
        header = split(first(rows),',')
        for line in rows[2:end]
            row = Dict(zip(header,split(line,',')))
            n,i = parse.(Int,(row["bins"],row["bin"]))
            a,c = load_checkpoint(joinpath(folder,"$n-$i-start.h5"))
            b,e = load_checkpoint(joinpath(folder,"$n-$i-end.h5"))
            c==e==cfg && a.nz==b.nz==101 && a.r==b.r && b.dt==parse(Float64,row["dt_used"]) ||
                error("Changed setup")
            if !haskey(history,n)
                history[n] = first(load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step-1))))
            end
            isequal(history[n],a) || error("Broken $(n)-bin trajectory")
            history[n] = b
            saved = Float64(_energy_components(b,cfg,bc.ext_halo).E_int -
                            _energy_components(a,cfg,bc.ext_halo).E_int)
            before,after = energy_variants(a,cfg),energy_variants(b,cfg)
            change(j) = Float64(sum(after[k][j]-before[k][j] for k in 1:a.nz))
            raw,species,totals,analytic = map(change,1:4)
            outer = Float64(sum((after[k][4]-before[k][4])-(after[k][1]-before[k][1]) for k in 92:101))
            imbalance = parse(Float64,row["imbalance"])
            result = (;step,bins=n,bin=i,imbalance,saved,raw,species,totals,analytic,outer)
            all(isfinite,values(result)) || error("Nonfinite energy")
            Experiment.append_row(joinpath(out,"storage.csv"),result)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    setprecision(BigFloat,256) do
        storage_test(ARGS...)
    end
end
