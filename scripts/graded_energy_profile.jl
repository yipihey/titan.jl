# Recover the H binding and ionization contributions at pinned density brackets.
include("graded_reference.jl")
using Titan.Constants: CHI_H_ERG, D0_H2_ERG
using Printf: @sprintf

function energy_profiles(lit,root,data,out)
    replay_tables(lit,root)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    initial,_ = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    nz = initial.nz
    n = Dict(137=>2,209=>4)[nz]
    ispath(out) && error("Choose a new output file")
    pins = Dict{Int,String}()
    for name in ("core.csv","dense.csv")
        lines = readlines(joinpath(data,name))
        for line in lines[2:end]
            row = Dict(zip(split(first(lines),','),split(line,',')))
            parse(Int,row["nz"])==nz || continue
            for side in ("left","right")
                step = parse(Int,row[side])
                pins[step] = row[side*"_sha"]
            end
        end
    end
    interval = n==2 ? (635:652) : (643:667)
    for step in sort!(union(collect(keys(pins)),interval))
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        get(pins,step,sha)==sha || error("Different checkpoint")
        st,c = load_checkpoint(path)
        st.step==step && st.r==initial.r && st.nnuc==R.NNUC_NS && cfg==c ||
            error("Different grid or composition layout")
        old = build_old_stage(st,cfg)
        # Two extra donor cells for the outer inflow reconstruction.
        for k in 1:(9*n+2)
            d = reference_composition(st,cfg,k).d
            inventory = (d.nH_tot+d.nD_tot)*E0_H/st.rho[k]
            binding = -D0_H2_ERG*d.nH2/st.rho[k]
            ion = CHI_H_ERG*d.nHp/st.rho[k]
            Experiment.append_row(out,(;nz,step,k,r=st.r[k+1],mass=old.dm[k],
                rho=st.rho[k],u=st.u[k+1],T=st.T[k],xH2=st.x_chem[R.I_H2,k],
                e=old.e_int[k],inventory,binding,ion,sha))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && energy_profiles(ARGS...)
