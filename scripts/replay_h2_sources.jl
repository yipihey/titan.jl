# Append signed H₂ chemistry from checkpoints to a separate copy of a
# coupled cloud export. The original spectral transfer is never replaced.
using Titan, Titan.ExplorerFrame, Titan.Residuals
using Titan.PrimordialNet: I_H2
include("experiment.jl")

function replay_h2_sources(dir,out,last_step)
    final,cfg,bc = Experiment.restore(dir)
    cfg.microphysics.include_h2_ali && final.nh2lev > 0 || error("Expected coupled cloud")
    0 <= last_step <= final.step || error("Expected saved step interval")
    base = joinpath(dir,"export")
    names,descs,scalars,frames = ExplorerFrame._read_index(joinpath(base,"frames.json"))
    any(occursin("h2_rate_",k) for k in names) && error("Source already includes H₂ rates")
    stepcol,timecol = (only(findall(==(key),scalars)) for key in ("step","time_s"))
    length(frames) > last_step || error("Missing frames")
    rec = recorder_open(mkdir(out))
    L = EqLayout(cfg)
    open(joinpath(base,"frames.f32")) do io
        open(joinpath(out,"sources.csv"),"w") do csv
            for step in 0:last_step
                f = frames[step+1]
                path = joinpath(dir,"ck","ck_"*lpad(step,9,'0')*".h5")
                hash = Experiment.digest(path)
                st,c = load_checkpoint(path)
                c == cfg && f.n == st.nz && f.s[stepcol] == st.step == step &&
                    f.s[timecol] == st.time && Experiment.digest(path) == hash ||
                    error("Checkpoint mismatch at step $step")
                seek(io,f.off)
                fields = [(k,d,Float64.(read!(io,Vector{Float32}(undef,f.n))))
                          for (k,d) in zip(names,descs)]
                for (key,values) in (("logT",log10.(st.T)),("logrho",log10.(st.rho)),
                                     ("xH2",st.x_chem[I_H2,:]))
                    stored = fields[only(findall(==(key),names))][3]
                    isequal(stored,Float32.(values)) || error("$key differs at step $step")
                end
                # The preparation pass evaluates local chemistry at the saved
                # endpoint, independently of subsequent line transport.
                sink = Titan.Trbdf2._line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,st.dt_next,1.,nothing)
                rates = ExplorerFrame._h2_sources(sink)
                ExplorerFrame._add_rate_columns!((k,d,v)->push!(fields,(k,d,v)),rates)
                step == 0 && println(csv,"step,zone,",join(first.(rates),','))
                worst = 0.
                for k in 1:st.nz
                    vals = [v[k] for (_,_,v) in rates]
                    all(isfinite,vals) || error("Nonfinite H₂ rates in zone $k at step $step")
                    terms,net = vals[1:end-1],last(vals)
                    # Six signed channels and the solver's conversion to
                    # fractional abundance and back. Use the absolute sum
                    # as scale even when the net rate is nearly zero.
                    scale = sum(abs,terms)
                    gap = abs(sum(terms)-net)
                    gap <= 8eps()*scale || error("H₂ imbalance in zone $k at step $step")
                    scale > 0 && (worst = max(worst,gap/scale))
                    println(csv,step,',',k,',',join(vals,','))
                end
                Experiment.append_row(joinpath(out,"checks.csv"),
                    (;step,time_s=st.time,sha256=hash,max_relative_gap=worst))
                frame = ExplorerFrameData(fields,scalars,f.s)
                record_frame!(rec,st,cfg;bc,frame)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==3 || error("Expected RUN NEW_DIR LAST_STEP")
    replay_h2_sources(ARGS[1],ARGS[2],parse(Int,ARGS[3]))
end
