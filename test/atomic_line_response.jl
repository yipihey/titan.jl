# Decompose the group 2 atomic emission using the same ordered Float64
# operations as the production solve. Keep material and all other bands fixed.
include("atomic_stage_inputs.jl")
include("atomic_products.jl")
import ForwardDiff as FD

function split_lines(out,x,r,m)
    energy=_Wide(m.hi,m.lo)
    if m.theta==0.5
        energy=(energy+_Wide(m.prior,m.prior_lo))*0.5
    end
    atomic_products(x,r,2,x.E2,energy;out)
end

function measure(out,x,edges,m)
    E=[x.E1,x.E2,x.E3,x.E4,x.E5,x.E6]
    r=atom_solution(x,E,edges)
    value(s)=s.H.Λ_bb_g[2]+s.He1.Λ_bb_g[2]+s.He2.Λ_bb_g[2]
    @assert value(r)==x.line
    split_lines(joinpath(out,"lines.csv"),x,r,m)
    x.band==0 || return
    d=value(atom_solution(x,[FD.Dual(e,Float64(g==2)) for (g,e) in enumerate(E)],edges))
    @assert isfinite(d)
    function response(e)
        E[2]=e
        value(atom_solution(x,E,edges))
    end
    for j in -16:16
        energy=nextfloat(x.E2,j)
        Experiment.append_row(joinpath(out,"neighbors.csv"),(;x.theta,j,energy,line=response(energy)))
    end
    for p in 8:4:52
        h=ldexp(x.E2,-p)
        left,right=x.E2-h,x.E2+h
        low,high=response(left),response(right)
        Experiment.append_row(joinpath(out,"slopes.csv"),(;x.theta,p,left,right,low,high,
            slope=(high-low)/(right-left),primal=FD.value(d),derivative=FD.partials(d)[1]))
    end
end

function trace(input,detail,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    rows=filter(x->x.k==18,numeric_table(input))
    @assert [(x.theta,x.band) for x in rows]==[(a,b) for a in (.5,1.) for b in (0,2)]
    source=filter(m->m.k==18 && m.g==2,numeric_table(joinpath(detail,"material.csv")))
    mkdir(out)
    for x in rows
        m=only(r for r in source if r.theta==x.theta && r.band==x.band)
        @assert m.mean==x.E2 && m.line==x.line
        measure(out,x,Atoms._DEFAULT_CR_EDGES_MG6,m)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && trace(ARGS...)
