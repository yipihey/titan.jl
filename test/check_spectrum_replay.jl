# Offline equivalence with the archives from the original solver and
# the separate process that replaced the two table vectors at startup.
# The managed run and its configuration are read-only.
using Titan, Test
using Titan.Trbdf2: H2Coupling, advance_step!
using Titan.NewtonKrylov: NKWorkspace
using Titan.Config: config_to_dict, config_from_dict
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))

function check(lit,root,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    mkdir(out)
    dir=joinpath(root,"r96")
    load(n) = Titan.load_checkpoint(joinpath(dir,"ck","ck_000000$n.h5"))
    initial,cfg = load(495)
    native,expected = load(496)
    @test expected==cfg
    @test initial.step==495 && native.step==496 && initial.dt_next==native.dt
    tables=Experiment.H2Inputs.load(lit)
    @test tables.source_sha256==cfg.microphysics.h2_tables_sha256
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    bc=Experiment.read_boundary(joinpath(dir,"boundary.toml"))
    # Check native again after using the alternative, in the same process.
    variants = hasproperty(cfg.microphysics,:h2_spectrum) ? ("racppk","native") : ("native",)
    for model in variants
        data=config_to_dict(cfg)
        if model=="racppk"
            data["microphysics"]["h2_spectrum"]=model
        end
        branch=config_from_dict(data)
        ref,c=Titan.load_checkpoint(joinpath(root,model,"1","trial-496.h5"))
        @test c==cfg
        state=copy(initial)
        L=Experiment.check_layout(state,branch)
        nk=NKWorkspace(L.neqn,state.nz+1;max_gmres=branch.solver.gmres_max_iter)
        lines=H2Coupling(tables,state.nz)
        res=advance_step!(state,nk,branch,bc,L;lines,dt_cap=native.dt,st_g_out=copy(initial))
        println((;model,res.ok,res.err_est,step=state.step,T=state.T[1],gmres=nk.gmres_total))
        flush(stdout)
        @test res.ok && res.mode==:trbdf2
        target=joinpath(out,model*".h5")
        Titan.save_checkpoint(target,state,branch)
        @test isequal(Titan.load_checkpoint(target),(state,branch))
        mismatches=Symbol[]
        for k in fieldnames(typeof(state))
            a,b=getfield(state,k),getfield(ref,k)
            isequal(a,b) && continue
            push!(mismatches,k)
            if a isa AbstractArray{Float64} && size(a)==size(b)
                diff=abs.(a.-b)
                gap,at=findmax(diff)
                println((;model,k,gap,at,new=a[at],reference=b[at],count=count(!iszero,diff)))
            end
        end
        @test isempty(mismatches)
    end
end

@testset "Managed H₂ spectrum against independent Run 96 trials" begin
    check(ARGS...)
end
