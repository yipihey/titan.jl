# Re-evaluate continuum extinction from saved gas states, verify the explorer
# profiles and bound direct attenuation of the prescribed blackbody dipole.
# julia --project=. scripts/bath_depths.jl NEW_DIR COUPLED_RUN [...]
using Titan
using Titan.MultigroupRad: planck_dB_group_fracs!
using Titan.Residuals: EqLayout, build_old_stage
using Titan.Trbdf2: _line_snapshot
include("experiment.jl")

# Each spherical shell is thickest along its inner tangent. Summing those
# lengths times extinction gives a conservative bound on ANY straight path
# through the piecewise-constant medium. The maximizing ray need not be
# the same in different shells. The diameter supplies a lower bound on
# the largest optical depth. Both are exact for a single uniform sphere.
function sightlines(r,χ)
    length(r) == length(χ)+1 && iszero(first(r)) && all(>(0),diff(r)) ||
        error("Expected a spherical mesh starting at the origin")
    all(x->0 <= x < Inf,χ) || error("Invalid extinction")
    τ = 0.0
    upper = 0.0
    means = similar(χ)
    for k in reverse(eachindex(χ))
        rin,rout = r[k],r[k+1]
        outer = τ
        τ += (rout-rin)*χ[k]
        means[k] = (outer+τ)/2
        upper += 2sqrt((rout-rin)*(rout+rin))*χ[k]
    end
    (;means,diameter=2τ,upper)
end

function check_profile(io,fields,frame,key,values)
    i = only(findall(==(key),fields))
    seek(io,frame.off+4*frame.n*(i-1))
    data = read!(io,Vector{Float32}(undef,frame.n))
    expected = [x>0 ? Float32(log10(x)) : Float32(NaN) for x in values]
    isequal(data,expected) || error("Stored $key disagrees with the solver")
end

function cloud_depths(dir,out)
    final,cfg,bc = Experiment.restore(dir)
    bc.rad_outer === :cmb && bc.T_rad_outer > 0 && cfg.mesh.regular_centre &&
        cfg.microphysics.include_h2_ali && final.nh2lev > 0 ||
        error("Expected a coupled cloud with incident blackbody radiation")
    fields,_,scalars,frames = Titan.ExplorerFrame._read_index(joinpath(dir,"export","frames.json"))
    stepcol = only(findall(==("step"),scalars))
    ng = final.ngroups
    w = planck_dB_group_fracs!(zeros(ng),bc.T_rad_outer,ng,cfg.radiation.edges_ev)
    all(>=(0),w) && sum(w) ≈ 1 || error("Invalid blackbody derivative weights")
    L = EqLayout(cfg)
    samples = 0
    open(joinpath(dir,"export","frames.f32")) do io
        for f in frames
            step = Int(f.s[stepcol])
            file = "ck_" * lpad(step,9,'0') * ".h5"
            st,c = load_checkpoint(joinpath(dir,"ck",file))
            st.step == step && f.n == st.nz && cfg == c || error("Mismatched frame $step")
            # The line-preparation pass returns the group's total continuum
            # extinction before evaluating line losses. No line solve required.
            diag = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,st.dt_next,1.,nothing)
            bound = 0.0
            for g in 1:ng
                opacity = view(diag[:chi_m],g,:)
                a = sightlines(st.r,opacity .* st.rho)
                check_profile(io,fields,f,"logkap_$g",opacity)
                check_profile(io,fields,f,"logtau_$g",a.means)
                samples += 2st.nz
                lost = -expm1(-a.upper)
                bound += w[g]*lost
                Experiment.append_row(joinpath(out,"groups.csv"),
                    (;run=basename(dir),step,group=g,w_g=w[g],a.diameter,a.upper,lost))
            end
            Experiment.append_row(joinpath(out,"depths.csv"),
                (;run=basename(dir),step,t_s=st.time,attenuation_bound=bound))
        end
    end
    println(basename(dir)," ",length(frames)," frames, ",samples," verified samples")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    out = mkdir(first(ARGS))
    foreach(dir->cloud_depths(dir,out),ARGS[2:end])
end
