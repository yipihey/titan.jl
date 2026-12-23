# Linearized central chemistry and temperature solve on a saved trajectory.
# Keep outer cells, mass, motion and radiation fixed during differentiation.
include("graded_feedback.jl")

function local_block(st,history,cfg,bc,L,h,θ,field,n,scale)
    L.ns==6 || error("Need the six-species network")
    trial = copy(st)
    function evaluate()
        s = inspect_stage(trial,history,cfg,bc,L,h,θ,field)
        all(s.snapshot[:rad_therm][1:n]) || error("Expected combined temperature rows")
        # Use the assembled temperature row directly, without subtracting
        # and then adding large exchange terms.
        [s.rows[(k-1)*L.neqn+(j==7 ? L.it : idx_x(L,j))] for k in 1:n for j in 1:7]
    end
    residual = evaluate()
    matrix = zeros(7n,7n)
    units = similar(residual)
    for k in 1:n, j in 1:7
        col = 7*(k-1)+j
        data = j==7 ? trial.T : view(trial.x_chem,j,:)
        v = data[k]
        units[col] = v
        v>0 || error("Expected positive abundances and temperatures")
        δ = scale*cbrt(eps(Float64))*v
        data[k] = v+δ
        plus = evaluate()
        data[k] = v-δ
        minus = evaluate()
        data[k] = v
        matrix[:,col] .= (plus-minus)*(v/((v+δ)-(v-δ)))
    end
    weights = maximum(abs,matrix;dims=2)
    all(>(0),weights) || error("Empty row")
    relative = -(matrix ./ weights) \ (residual ./ vec(weights))
    # One conditional correction only. Reject a trial outside the finite
    # difference stencil rather than extrapolate the local response.
    maximum(abs,relative)<scale*cbrt(eps(Float64)) || error("Nonlocal update")
    for k in 1:n
        off = 7*(k-1)
        for j in 1:6
            trial.x_chem[j,k] += units[off+j]*relative[off+j]
        end
        trial.T[k] += units[off+7]*relative[off+7]
    end
    trial,relative
end

function check_block(out,info,stage,history,cfg,bc,L,h,θ,n,scale)
    expected,field = held[θ]
    trial,rel = local_block(stage,history,cfg,bc,L,h,θ,field,n,scale)
    start = inspect_stage(trial,history,cfg,bc,L,h,θ,field)
    outcome = correct_stage!(trial,history,cfg,bc,L,h,θ,field,start,expected)
    finish = inspect_stage(trial,history,cfg,bc,L,h,θ,field)
    w = _resid_ws(Float64,trial.nz,L.ng,L.ns,trial.nnuc)
    w.dmθ==finish.snapshot[:dm] && w.xθ==finish.snapshot[:h2_x] || error("Stale fluxes")
    terms = [tracer_terms(w,trial,L,finish.rows,1:n,j) for j in 1:6]
    for k in 1:n
        energy = finish.data[k]
        for j in 1:6
            t = terms[j][k]
            transfer = h*(t.adv+t.mix)
            history_g = history.dm[k]*history.x_chem[j,k]
            value = trial.x_chem[j,k]
            required = (muladd(w.dmn[k],value,-history_g)-transfer)/w.dmn[k]
            kinetic = h*t.chem/t.g
            gap = h*t.residual/t.g
            row = (;trial.nz,info.step,info.bins,info.bin,theta=θ,k,j,scale,
                   delta=rel[7*(k-1)+j],temperature_delta=rel[7k],saved=stage.x_chem[j,k],
                   value,history_g,transfer,mass=w.dmn[k],required,kinetic,gap,
                   outcome,finish.closed,before=start.data[k].gas_erg/start.data[k].scale,
                   after=energy.gas_erg/energy.scale,total=(energy.gas_erg+energy.continuum_erg)/energy.scale)
            Experiment.append_row(joinpath(out,"block.csv"),row)
        end
    end
    trial
end

function audit_block(lit,root,out,step,bins...)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        for (θ,state,history,h,expected) in ((0.5,stage,old,GAMMA*info.dt_used,lines.midpoint_rows),
                                            (1.,st,bdf,C2*info.dt_used,lines.endpoint_rows))
            rows,field = held[θ]
            ref = inspect_stage(state,history,cfg,bc,L,h,θ,field)
            rows===expected && ref.rows==expected && ref.closed || error("Unreproduced stage")
        end
        for scale in (1.,0.5)
            mid = check_block(out,info,stage,old,cfg,bc,L,GAMMA*info.dt_used,0.5,n,scale)
            updated = combine_bdf2_old(before,mid,cfg;bc,old_n=old)
            check_block(out,info,st,updated,cfg,bc,L,C2*info.dt_used,1.,n,scale)
        end
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),parse.(Int,collect(bins));observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_block(ARGS...)
