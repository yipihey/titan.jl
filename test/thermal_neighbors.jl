# Probe copied, post-correction fields. Never feed a perturbed state into
# the integrator. Only deserialize trial data produced locally by this solver.
include("thermal_spacing.jl")

function sample(x,st,k,g,call,shift,base)
    (;old,cfg,bc,L,dt,theta) = x
    s = shift==0 ? base : _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    @assert s[:rad_therm]==base[:rad_therm]
    i = (k-1)*L.neqn
    row(j) = s[:residual][i+idx_E(L,j)]
    temp = s[:residual][i+L.it]
    combined = s[:rad_therm][k]
    gas = combined ? temp-sum(row(j) for j in 1:L.ng) : temp
    acoustic = s[:dm][k]*s[:cs][k]^2
    tol = cfg.solver.newton_tol
    E = st.E[g,k]
    # At fixed material coefficients, d(gas)/dE = -theta*m*c*kappa.
    # The explicit storage derivative cancels against the total row.
    slope = -theta*s[:dm][k]*C_LIGHT*base[:kap_E][g,k]
    (;call,k,g,shift,dt,theta,E,gas,acoustic,tol,temp,group=row(g),slope,combined,
      ratio=gas*dt/acoustic/tol,masked=x.mask[i+idx_E(L,g)])
end

function probe(io,x,call)
    (;trial,old,cfg,bc,L,dt,theta) = x
    s = _line_snapshot(trial,old,cfg,bc,L,dt,theta,nothing)
    s[:residual]==x.corrected || error("Residual changed at call $call")
    for k in 1:trial.nz
        abs(sample(x,trial,k,1,call,0,s).ratio)>1 || continue
        for g in 1:L.ng
            for shift in (0,-1,1)
                st = copy(trial)
                st.E[g,k] = nextfloat(st.E[g,k],shift)
                @assert st.E[g,k]>0 && isfinite(st.E[g,k])
                write_terms(io,(sample(x,st,k,g,call,shift,s),))
            end
        end
    end
end

function neighbors(lit,root,out,indices)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(out)
    replay_tables(lit,root)
    open(out,"w") do io
        for i in indices
            probe(io,deserialize(joinpath(root,"call-$i.jls")),i)
            flush(io)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    neighbors(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
end
