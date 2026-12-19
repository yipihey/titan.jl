include("experiment.jl")
using Titan
using Titan.State: density_tail
using Titan.StellarDiagnostics: surfaces
using Printf

# A high word can repeat for many accepted steps at a late epoch.
function require_same_clock(a,b)
    (a.time,a.time_lo) == (b.time,b.time_lo) ||
        error("Compare at matching physical times, including time_lo. Set --until for each run.")
    nothing
end

# Subtract the stored pairs before rounding the difference. Older
# checkpoints can carry a remainder for just group 1, or none at all.
function stored_delta(x,xlo,y,ylo)
    W = Base.TwicePrecision{Float64}
    Float64(W(y,ylo)-W(x,xlo))
end

density_delta(a,b,k) = stored_delta(a.rho[k],density_tail(a,k),b.rho[k],density_tail(b,k))

function max_delta(a,b,field)
    if field == :rho
        return maximum(k -> abs(density_delta(a,b,k)), eachindex(a.rho))
    elseif field == :E
        return maximum(CartesianIndices(a.E); init=0.0) do i
            abs(stored_delta(a.E[i],get(a.E_lo,Tuple(i),0.0),b.E[i],get(b.E_lo,Tuple(i),0.0)))
        end
    end
    x,y = getproperty(a,field),getproperty(b,field)
    maximum(i -> abs(y[i]-x[i]),eachindex(x,y);init=0.0)
end

function prepare_spectrum(path,configs...)
    # Surface diagnostics evaluate the sound speed using the checkpoint EOS.
    required = [m.h2_tables_sha256 for m in configs if m.h2_spectrum === :racppk]
    isempty(required) && return
    isnothing(path) && error("Comparing RACPPK checkpoints requires --h2-tables DIR")
    all(==(Experiment.digest(Experiment.H2Inputs.TABLES)), required) ||
        error("RACPPK checkpoint and H₂ manifest differ")
    Experiment.H2Inputs.load(path)
    nothing
end

function compare(left,right,path=nothing)
    a,b = Experiment.restore(left), Experiment.restore(right)
    @printf("times [s] %.17g %.17g\n",a.st.time,b.st.time)
    @printf("time_lo [s] %.17g %.17g\n",a.st.time_lo,b.st.time_lo)
    require_same_clock(a.st,b.st)
    prepare_spectrum(path,a.cfg.microphysics,b.cfg.microphysics)
    println("same config = ",a.cfg == b.cfg)
    println("same boundaries = ",Experiment.boundary_dict(a.bc) == Experiment.boundary_dict(b.bc))
    println("identical state and controller = ",isequal(a.st,b.st))
    summary(p) = (;rho_c=p.st.rho[1], T_c=p.st.T[1], surfaces(p.st,p.cfg)...)
    x,y = summary(a),summary(b)
    println("quantity                 left            right           right-left")
    for k in keys(x)
        delta = k == :rho_c ? density_delta(a.st,b.st,1) : Float64(y[k])-Float64(x[k])
        @printf("%-24s %.8g %.8g %+.8g\n",string(k),Float64(x[k]),Float64(y[k]),delta)
    end
    if a.st.r == b.st.r
        for field in (:rho,:u,:T,:E,:F,:w,:Y_nuc,:x_chem)
            v,w=getfield(a.st,field),getfield(b.st,field)
            size(v)==size(w) && println("max abs Δ",field," = ",max_delta(a.st,b.st,field))
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    compare(ARGS...)
end
