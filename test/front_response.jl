# Local conditioning of all six species across the candidate shock.
# Only copies of stored stages are varied. No trial feeds the next stage.
include("front_h2.jl")
using LinearAlgebra: cond

function probe_stage(out,shells,n,i,st,old,cfg,bc,L,h,theta)
    @assert L.ns==6 && first(shells)>1 && last(shells)<st.nz
    ids = [(k,s) for k in shells for s in 1:L.ns]
    x = [st.x_chem[s,k] for (k,s) in ids]
    @assert all(>(0),x)
    snap(q) = _line_snapshot(q,old,cfg,bc,L,h,theta,nothing)
    base = snap(st)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    mass = [w.dmn[k] for (k,s) in ids]
    residual(data) = [data[:residual][(k-1)*L.neqn+idx_x(L,s)] for (k,s) in ids]
    original = residual(base)
    # Change of fraction at the saved final mass, divided by abundance.
    # Scale the equations once at the original state.
    scale = (h ./ mass) ./ x
    function sample(y,kT=0,T=0.)
        q = copy(st)
        for (a,(k,s)) in enumerate(ids)
            q.x_chem[s,k] = y[a]
        end
        kT!=0 && (q.T[kT]=T)
        @assert all(>(0),y) && all(q.x_chem[s,k]+q.x_chem[s+1,k]<1 for k in shells for s in 1:2:5)
        r = residual(snap(q))
        @assert all(isfinite,r)
        r
    end
    # Record each signed difference, including when theta averaging
    # rounds two adjacent endpoint values to the same stage state.
    for (a,(k,s)) in enumerate(ids)
        s==I_H2 || continue
        for j in 0:L.ns
            v = j==0 ? st.T[k] : st.x_chem[j,k]
            function neighbour(value)
                j==0 && return sample(x,k,value)[a]
                y = copy(x)
                y[findfirst(==((k,j)),ids)] = value
                sample(y)[a]
            end
            minus,plus = neighbour(prevfloat(v)),neighbour(nextfloat(v))
            Experiment.append_row(joinpath(out,"adjacent.csv"),
                (;n,i,theta,k,j,v,h,mass=mass[a],x=x[a],base=original[a],minus,plus))
        end
    end
    # Three central-difference spacings surrounding cbrt(eps(Float64)).
    # Use the actual argument spacing in case either endpoint rounds.
    for spacing in (2.0^-16,2.0^-17,2.0^-18)
        J = zeros(length(x),length(x))
        for col in eachindex(x)
            p,m = copy(x),copy(x)
            p[col] *= 1+spacing
            m[col] *= 1-spacing
            J[:,col] .= scale .* (sample(p).-sample(m)) .* (x[col]/(p[col]-m[col]))
        end
        # Solve for relative corrections. Store the entire linear system
        # so that an independent check can use higher precision.
        delta = -(J \ (original .* scale))
        y = x .* (1 .+ delta)
        post = sample(y)
        condition = cond(J)
        @assert all(isfinite,delta) && isfinite(condition)
        for (a,(k,s)) in enumerate(ids)
            Experiment.append_row(joinpath(out,"response.csv"),
                (;n,i,theta,k,s,spacing,h,mass=mass[a],x=x[a],base=original[a],
                  relative=delta[a],trial=y[a],after=post[a],condition))
        end
        open(joinpath(out,"matrix.csv"),"a") do f
            for row in eachrow(J)
                println(f,join(row,','))
            end
        end
    end
    @assert original==residual(snap(st))
end

function response_window(lit,root,window,out,start,shells,counts)
    mkdir(out)
    visit_front_stages(lit,root,window,start,counts) do args...
        probe_stage(out,shells,args...)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    response_window(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Int,ARGS[6]):parse(Int,ARGS[7]),parse.(Int,ARGS[8:end]))
end
