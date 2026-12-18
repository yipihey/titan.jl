# Independent per-group slopes from the full level solutions, using the
# archived material points. No stage observer or source replacement.
include("../scripts/cloud_refined_balance.jl")
include("atomic_slope.jl")
using LinearAlgebra: BLAS

function check_slopes(inputs,file)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(file)
    samples=numeric_table(inputs)
    @assert length(samples)==116
    for x in samples
        E=[x.E1,x.E2,x.E3,x.E4,x.E5,x.E6]
        edges=Atoms._DEFAULT_CR_EDGES_MG6
        r=atom_solution(x,E,edges)
        function summary(track)
            Atoms.solve_cr_triplet_summary(x.T,x.ne,x.nH,x.nHp,x.nHe,x.nHep,x.nHepp,E,length(E),edges;
                x.dr,x.N_col_H,x.N_col_He1,x.N_col_He2,x.nc,x.α3_H,x.α3_He,
                x.dmu_H,x.dmu_He1,x.dmu_He2,track_line_slope=track)
        end
        a,b=summary(false),summary(true)
        @assert a.line_slope===nothing && a.buf==b.buf
        @assert a.H.Λ_bb_g[2]==x.H && a.He1.Λ_bb_g[2]==x.He1 && a.He2.Λ_bb_g[2]==x.He2
        reference=frozen_lines!(zeros(length(E)),x,r,E)
        ordered=frozen_lines!(zeros(length(E)),x,r,E;order=(1,3,2))
        for g in eachindex(E)
            @assert (r.H.Λ_bb_g[g],r.He1.Λ_bb_g[g],r.He2.Λ_bb_g[g])==
                    (a.H.Λ_bb_g[g],a.He1.Λ_bb_g[g],a.He2.Λ_bb_g[g])
            # The integrated path must solve He II before He I.
            # Repeat that addition order for an exact check.
            actual=b.line_slope[g]
            @assert isfinite(actual) && actual==ordered[g]
            Experiment.append_row(file,(;x.theta,x.k,x.band,g,reference=reference[g],actual))
        end
    end
end

check_slopes(ARGS...)
