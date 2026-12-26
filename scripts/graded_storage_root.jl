# Frozen integrated gas equation. Vary only the final EOS temperature.
include("graded_branch_energy.jl")

# Retain the best sampled residual. Sign bisection needs no assumption
# that the rounded energy is monotone, but can miss a better sample.
function bracket_storage(residual,T)
    r = residual(T)
    best = (0,r)
    iszero(r) && return best
    a,b = 0,(r>0 ? -1 : 1)
    function probe(i)
        t = nextfloat(T,i)
        isfinite(t) && t>0 || error("No physical bracket")
        y = residual(t)
        isfinite(y) || error("Invalid gas storage")
        abs(y)<abs(best[2]) && (best=(i,y))
        signbit(y)==signbit(r) && !iszero(y)
    end
    while probe(b)
        a,b = b,Base.checked_mul(b,2)
    end
    while abs(b-a)>1
        m = a+div(b-a,2)
        if probe(m)
            a = m
        else
            b = m
        end
    end
    best
end

function storage_roots(lit,root,terms,out)
    replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    rows = readlines(joinpath(terms,"shells.csv"))
    header = split(first(rows),',')
    records = [Dict(zip(header,split(line,','))) for line in rows[2:end]]
    ispath(out) && error("Choose a new result file")
    for step in (698,699)
        a,b = map((step-1,step)) do i
            st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",i)))
            c==cfg && st.step==i && st.nz==209 || error("Unexpected cloud")
            st
        end
        a.r==b.r && cfg.mesh.mode==:eulerian || error("Expected fixed mesh")
        left,right = map(st->shell_energies(st,cfg,bc.ext_halo),(a,b))
        cols = state_lyman_cols(b,cfg)
        for k in 200:209
            row = only(r for r in records if parse(Int,r["step"])==step && parse(Int,r["k"])==k)
            readval(key) = parse(Float64,row[key])
            x,y = left[k],right[k]
            T = b.T[k]
            readval("bins")==readval("bin")==1 && readval("T")==T && readval("e")==y.e ||
                error("Unmatched integrated row")
            energies = reference_energies(b,cfg,cols,k)
            # The intermediate stage storage cancels in the weighted sum.
            # The neutral reference must be restored separately at each end.
            gas = readval("mid")+readval("endpoint")
            correction(z) = z.mass*(z.offset+z.v-z.e)
            rebased = Float64(gas + (correction(y)-correction(x)))
            mass = Float64(y.mass)
            ordinary(t) = gas + mass*(first(energies(t))-y.e)
            restored(t) = rebased + mass*(last(energies(t))-y.v)
            old_steps,old_best = bracket_storage(ordinary,T)
            new_steps,new_best = bracket_storage(restored,T)
            Experiment.append_row(out,(;step,k,T,gas,rebased,old_steps,old_best,new_steps,new_best,
                spacing=mass*eps(y.e),shift_spacing=mass*eps(y.v)))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    setprecision(256) do
        storage_roots(ARGS...)
    end
end
