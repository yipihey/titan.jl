# Inspect the rejected search directions without taking a simulation step.
include("native_cloud_lw.jl")
struct EndSearch <: Exception end
const trials = NamedTuple[]

function inspect(nk,L,w,scale,it,kind,alpha,before,after,st,trial)
    @assert isfinite(after)
    function metrics(r)
        v = [abs(r[i]/(scale[i]>0 ? scale[i] : 1.))*w[i] for i in eachindex(r)]
        peak = argmax(v)
        lw(i) = mod1(i,L.neqn) in (10,11)
        other = sqrt(sum(v[i]^2 for i in eachindex(v) if !lw(i)))
        (;peak=v[peak],zone=cld(peak,L.neqn),eq=mod1(peak,L.neqn),other)
    end
    a,b = metrics(nk.R0),metrics(nk.R_try)
    i = Titan.Residuals.idx_E(L,3)
    j = Titan.Residuals.idx_F(L,3)+L.neqn
    push!(trials,(;it,kind,alpha,before,after,without_before=a.other,without_after=b.other,
        b.zone,b.eq,b.peak,gmres=nk.gmres_total,wmax=maximum(abs,trial.w-st.w),
        masked=nk.floor_mask[i],energy=st.E[3,1],trial_energy=trial.E[3,1],
        flux=st.F[3,2],trial_flux=trial.F[3,2],flux_mask=nk.floor_mask[j],
        weight=w[i],row_scale=scale[i],raw=nk.R0[i],raw_trial=nk.R_try[i],
        change=nk.δ[i],radius=st.r[2]))
end

function search(body,paired)
    marker = "u_grid_prescribed, tpre_it, row_mer, w_row)"
    parts = split(body,marker)
    @assert length(parts)==4
    for (i,kind) in enumerate(("newton","constrained","fallback"))
        parts[i+1] = "\nMain.inspect(nk,L,w_row,row_mer,it,:$kind,α,merit0,merit1,st,st_try)"*parts[i+1]
    end
    traced = join(parts,marker)
    if paired
        # Isolate the effect of this direction only. Hold the two LW
        # increments at zero and still evaluate the full merit function.
        point = "merit1 = _trial_merit!"
        traced = replace(traced,point=>"""
            if it==2
                for j in 1:(st.nz+1)
                    nk.δ[(j-1)*L.neqn + L.iE0 + 5] = 0.
                    nk.δ[(j-1)*L.neqn + L.iE0 + 6] = 0.
                end
            end
            $point""";count=1)
    end
    replace(traced,"for it in 1:maxit"=>"for it in 1:maxit\n it==3 && throw(Main.EndSearch())")
end

function probe(root,lit,out)
    try
        replay(root,lit,out,"step","134")
        error("Did not reach the expected stopping point")
    catch err
        err isa EndSearch || rethrow()
    end
    @assert length(corrections)==2
    for row in trials
        Experiment.append_row(joinpath(out,"search.csv"),row)
    end
end

function free_lw(root)
    # Retain the hard positivity constraint. In a disposable process omit
    # the additional draining heuristic for LW, in both active-set passes.
    for name in ("_apply_active_floor_projection!","_augment_active_floor_mask!")
        file,body = source_function(root,"solver/ActiveSet.jl",name;
            supported=("1cfef50223687b4fdfdfc9eb099292ee5d865a8c8e4f2fcc29966d55cd1d8238",))
        marker = "has_ext ? old.E_vol[g, k] : nothing"
        @assert count(marker,body)==1
        Base.include_string(NK,replace(body,marker=>"has_ext && g!=3 ? old.E_vol[g, k] : nothing"),file)
    end
end

const paired = first(ARGS)=="--paired"
if paired
    popfirst!(ARGS)
elseif first(ARGS)=="--free-lw"
    popfirst!(ARGS)
    free_lw(ARGS[1])
end
install_observer(ARGS[1];transform=body->search(body,paired))
Base.invokelatest(probe,ARGS...)
