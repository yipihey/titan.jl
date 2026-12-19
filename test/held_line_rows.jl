# Capture the final held H2 losses and gas rows before the next stage overwrites them.
include("../scripts/cloud_gas_rows.jl")

const losses = Dict{Float64,Vector{Float64}}()
function observe_lines(;before_refresh="")
    file,src = pinned_method(joinpath(pkgdir(Titan),"src/solver/H2Coupling.jl"),"_solve_stage!";
        arguments="lines::H2Coupling",
        supported=("e1fee1f7f52f0a9cf920f9f96a8f70d14a880790b666033e72b5028600eee721",
                   "ee5b4f13866ec676b6312505081ace0dd093a1442cf64f1c78df9bd9da0996c7"))
    anchor="status.converged || return status\n            if θ == 1"
    @assert count(anchor,src)==1
    replacement="""status.converged || return status
                Main.losses[θ] = sink[:h2_volume] .* sink[:h2_loss]
                if θ == 1"""
    if !isempty(before_refresh)
        refresh = "field = _transfer!(lines,sink,cfg,bc;guess)"
        @assert count(refresh,src)==1
        src = replace(src,refresh=>before_refresh*"\n        "*refresh)
    end
    Base.include_string(Titan.Trbdf2,replace(src,anchor=>replacement),file)
end

function record_lines(dir,b,L,lines,res)
    for (j,theta,balance,rows) in ((1,0.5,res.h2.midpoint,lines.midpoint_rows),
                                    (2,1.,res.h2.endpoint,lines.endpoint_rows))
        held = pop!(losses,theta)
        @assert sum(held)==balance.held
        for k in 1:b.nz
            Experiment.append_row(joinpath(dir,"held.csv"),
                (;step=b.step,j,k,loss=held[k],residual=rows[(k-1)*L.neqn+L.it]))
        end
    end
end
