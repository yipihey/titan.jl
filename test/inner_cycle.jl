# Evaluate chemistry in all the refined shells of a check_inner_collapse
# archive with the original solver. The optional ion diagnostics add
# one residual evaluation on each side of three stored abundances.
include("../scripts/cloud_hd_cycle.jl")

function adjacent_sources(st,cfg,bc,L,n,species)
    map((prevfloat,nextfloat)) do shift
        trial = copy(st)
        x = view(trial.x_chem,species,1:n)
        x .= shift.(x)
        all(>(0),x) && all(x .!= view(st.x_chem,species,1:n)) ||
            error("Need an interior abundance and independent trial state")
        all(i -> trial.x_chem[I_DP,i]+trial.x_chem[I_HD,i]<1 &&
                 colliders(trial,cfg,i).nH>0,1:n) || error("Outside chemical simplex")
        # cloud_snapshot reuses one workspace. Retain only the perturbed row.
        cloud_snapshot(trial,cfg,bc,L).w.dx_dt[species,1:n]
    end
end

function inner_cycle(tables,root,out,ions=nothing)
    ispath(out) && error("Choose a fresh output")
    if !isnothing(ions)
        (ispath(ions) || abspath(ions)==abspath(out)) && error("Choose a separate fresh ion output")
    end
    pin = joinpath(root,"pin","prefix.sha256")
    names = readdir(joinpath(root,"ck"))
    steps = sort([parse(Int,m[1]) for name in names
                  for m in eachmatch(r"^ck_(\d+)\.h5$",name)])
    ref,cfg,bc = verified_replay_context(root,pin,steps)
    first(steps)==0 && length(steps)>1 || error("Missing anchor or samples")
    n = Dict(101=>36,137=>72)[ref.nz]
    replay_tables(tables,cfg)
    L = Experiment.check_layout(ref,cfg)
    for step in steps[2:end]
        st = archived_cloud_state(root,cfg,step)
        st.r==ref.r || error("Grid changed")
        if !isnothing(ions)
            dp = adjacent_sources(st,cfg,bc,L,n,I_DP)
            hd = adjacent_sources(st,cfg,bc,L,n,I_HD)
            h2 = adjacent_sources(st,cfg,bc,L,n,I_H2)
        end
        (;w) = cloud_snapshot(st,cfg,bc,L)
        for i in 1:n
            row = shell_cycle(st,cfg,w,i)
            Experiment.append_row(out,(;shell=i,row...))
            if !isnothing(ions)
                # Read the small D⁺ population directly. Subtracting D and HD
                # from the total destroys precision in cool, weakly ionized gas.
                (;nHp,nDp) = colliders(st,cfg,i)
                T = row.T
                Experiment.append_row(ions,(;shell=i,step,T,nHp,nDp,
                    k50=Net.hd_k50(T),k51=Net.hd_k51(T),
                    k52=Net.hd_k52(T),k53=Net.hd_k53(T),
                    dp_net=w.dx_dt[I_DP,i]*row.nD_tot,
                    dp_lo=dp[1][i]*row.nD_tot,dp_hi=dp[2][i]*row.nD_tot,
                    hd_lo=hd[1][i]*row.nD_tot,hd_hi=hd[2][i]*row.nD_tot,
                    h2_lo=h2[1][i]*row.nH_tot/2,h2_hi=h2[2][i]*row.nH_tot/2))
            end
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

length(ARGS) in (3,4) || error("Expected TABLES SLICE OUTPUT.csv [IONS.csv]")
inner_cycle(ARGS...)
