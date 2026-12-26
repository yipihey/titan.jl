# Offline only. Dispatch on the spectral continuum in this Julia process
# to pass quadrature settings through every original material-field solve.
include("graded_line_options.jl")
using Titan.H2Lines: H2ALIWorkspace, SpectralContinuum
using Titan.H2Levels: H2Tables
import Titan.H2Lines: material_field!

const sampling = Ref((1,2))
const sweeps = Ref(0)
function material_field!(ws::H2ALIWorkspace,tables::H2Tables,r,ρ,T,nH,nH2,nHe,nHp,ne,
                         χ::SpectralContinuum;kwargs...)
    a,f = sampling[]
    sweeps[] += 1
    sig = Tuple{H2ALIWorkspace,H2Tables,Vararg{Any,9}}
    invoke(material_field!,sig,ws,tables,r,ρ,T,nH,nH2,nHe,nHp,ne,χ;
           rays_per_shell=a,samples_per_width=f,kwargs...)
end

function coupled_grid(lit,root,out,arg)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    step = parse(Int,arg)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
    hashes = Experiment.digest.(paths)
    (s,a0),(ref,b0) = load_checkpoint.(paths)
    a0==cfg==b0 && s.step==step-1 && ref.step==step<=latest.step || error("Invalid references")
    mkdir(out)
    Experiment.append_row(joinpath(out,"inputs.csv"),(;step,start=hashes[1],stop=hashes[2]))
    for (label,a,f) in (("cold",1,2),("coarse",1,1),("split",2,1),("angle",2,2),
                        ("frequency",1,4),("fine",4,2),("control",1,2))
        sampling[] = (a,f)
        sweeps[] = 0
        trial = line_trial(tables,s,ref,cfg,bc,out,label)
        trial===nothing && error("Trial did not reach the reference time")
        trial.transfers==sweeps[]>0 || error("Missed a transfer")
        st = trial.st
        Experiment.append_row(joinpath(out,"controller.csv"),
            (;step,label,a,f,st.dt_next,sweeps=sweeps[]))
        for (point,state) in (("midpoint",trial.stage),("endpoint",st))
            for i in 1:state.nz
                Experiment.append_row(joinpath(out,"profile.csv"),
                    (;step,label,point,i,T=state.T[i],rho=state.rho[i],xH2=state.x_chem[I_H2,i]))
            end
        end
    end
    hashes==Experiment.digest.(paths) || error("Reference changed")
end

abspath(PROGRAM_FILE)==(@__FILE__) && coupled_grid(ARGS...)
