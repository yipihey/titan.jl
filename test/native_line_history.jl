# Process-local Anderson trial on the native H₂ coupling, using the original
# timestep cap and fresh solver workspaces. No accepted state is patched.
include("weak_cloud_step.jl")
using Titan.H2Lines: H2MaterialField
using LinearAlgebra: svd

const depth = Ref(1)
const log_file = Ref("")
const past = Tuple{H2MaterialField,Vector{Float64}}[]
const provisional = Ref(false)
const strict_pass = Ref(false)

function intermediate(body)
    # Never loosen the final solve. The first small formal defect switches
    # the remainder of this stage back to the ordinary convergence tests.
    replace(trial(body),"qs_conv = Main.weak_update" =>
        "qs_conv = Main.provisional[] && !Main.strict_pass[] && Main.weak_update")
end

function accelerated(f,r,history)
    # Columns are differences from the current residual. Choose affine
    # coefficients minimizing the Euclidean norm of the signed thermal defect.
    # A direction below roundoff at matrix scale cannot be resolved.
    D = reduce(hcat,[d-r for (_,d) in history])
    U,S,V = svd(D)
    minimum(S)>maximum(size(D))*eps(Float64)*maximum(S) || return nothing
    weights = -(V*((U'*r)./S))
    all(isfinite,weights) || return nothing
    beta,J = copy(f.β),copy(f.J)
    base = f.absorbed ./ f.ρ
    absorbed = copy(base)
    for ((prev,_),a) in zip(history,weights)
        @. beta += a*(prev.β-f.β)
        @. J += a*(prev.J-f.J)
        @. absorbed += a*(prev.absorbed/prev.ρ-base)
    end
    absorbed .*= f.ρ
    all(x->0<=x<Inf,beta) && all(x->0<=x<Inf,J) && all(isfinite,absorbed) || return nothing
    H2MaterialField(f.tables,beta,J,f.ortho,f.ρ,absorbed)
end

function refresh(f,r,previous,b,dt,theta,predicted,small,remaining)
    b.solves==1 && empty!(past)
    next = f
    method = :fresh
    if !small && previous!==nothing && remaining>=2
        if length(past)>=2
            proposal = accelerated(f,r,past)
            if proposal!==nothing
                method = :anderson
                next = proposal
            end
        end
        if next===f
            a = Titan.Trbdf2._line_secant_weight(r,previous.defect)
            next = Titan.Trbdf2._line_prediction(f,previous.field,a)
            method = next===f ? :fresh : :secant
        end
    end
    weak = !isempty(decisions) && last(decisions).ok && last(decisions).correction==length(corrections)
    strict_pass[] |= small
    Experiment.append_row(log_file[],(;dt,theta,b.solves,b.newton,b.gmres,b.relative,
        b.thermal,b.thermal_zone,predicted,small,method,weak))
    push!(past,(f,r))
    length(past)>depth[] && popfirst!(past)
    next,weak
end

function install_trial(root)
    file,src = stage_source(root)
    check = "if small && !predicted"
    hook = "next_field,weak = Main.refresh(field,defect,previous,balance,dt,θ,predicted,small,cfg.solver.newton_max_iter-iteration)"
    original = "field = _line_prediction(fresh,previous.field,weight)"
    @assert count(check,src)==count(original,src)==1
    install_observer(root;transform=intermediate)
    Base.include_string(Titan.Trbdf2,replace(src,"previous = nothing"=>"previous = nothing; Main.strict_pass[] = false",
                                             check=>hook*"\n        "*check*" && !weak",
                                             original=>"field = next_field"),file)
end

function run_trial(root,lit,out,step,args...)
    mkdir(out)
    reference = joinpath(root,"ck","ck_"*lpad(step,9,'0')*".h5")
    st,cfg = Experiment.load_checkpoint(reference)
    @assert st.step==parse(Int,step) && cfg.solver.h2_iteration===:secant
    for label in args
        empty!(decisions)
        empty!(history)
        empty!(corrections)
        provisional[] = startswith(label,"p")
        depth[] = parse(Int,provisional[] ? label[2:end] : label)
        @assert depth[]>0
        log_file[]=joinpath(out,label*".csv")
        replay(root,lit,joinpath(out,label),"step",step,string(st.dt))
        for row in decisions
            Experiment.append_row(joinpath(out,label,"decisions.csv"),row)
        end
        @assert Experiment.load_checkpoint(joinpath(out,label,"ck",basename(reference)))[1].dt==st.dt
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_trial(ARGS[1])
    Base.invokelatest(run_trial,ARGS...)
end
