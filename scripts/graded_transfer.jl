# Frozen gas test. Run with the original solver project and checkpoint data.
include(joinpath(dirname(Base.active_project()),"scripts","compare_h2_sweeps.jl"))
include("h2_subdivision.jl")

function frozen(input,tables,n,angles,freq)
    x,s = input.x,input.spectrum
    r,u = split_faces(x.r,n),split_faces(x.u,n)
    T = repeat(x.T;inner=n)
    gas = map(a->repeat(a;inner=n),x.n)
    spec = Titan.H2Lines.SpectralContinuum(repeat(s.χ;inner=(1,n)),repeat(s.jν;inner=(1,n)))
    ws = Titan.H2Lines.H2ALIWorkspace(length(T),tables.model)
    result = Titan.H2Lines.solve_h2_ali!(ws,r,T,gas...,spec;u,T_cmb=x.T_cmb,tables,
        tol=1e-12,rays_per_shell=angles,samples_per_width=freq)
    result.converged || error("Unconverged ALI")
    if (n,angles,freq)==(1,1,2)
        bits(ws.pops)==bits(input.st.h2_pops) || error("Stored population mismatch")
    end
    dv = [Titan.MeshMotion.zone_volume(r[i],r[i+1],true) for i in eachindex(T)]
    group(a) = vec(sum(reshape(a .* dv,n,:);dims=1))
    net = group(ws.Λ_net .- ws.Λ_cont)
    continuum = group(ws.Λ_cont)
    (;result,net,gas_loss=group(ws.Λ_net),continuum,absorbed=sum(continuum),escape=last(ws.luminosity))
end

function study(args)
    root,run,out = args[1:3]
    quadrature = args[4]=="--quadrature"
    grid = args[4]=="--grid"
    cases = if quadrature
        # Start with the saved discretization before changing either axis.
        [(1,a,f) for a in (1,2,4) for f in (2,1,4)]
    elseif grid
        [(n,a,2) for n in (1,2,4) for a in (1,2,4,8)]
    else
        [(1,1,2),(1,2,2),(1,4,2),(1,1,4),(2,1,2),(2,2,2),(4,1,2)]
    end
    steps = parse.(Int,args[(grid || quadrature ? 5 : 4):end])
    !isempty(steps) && allunique(steps) || error("Expected distinct checkpoints")
    tables = Experiment.H2Inputs.load(root)
    mkdir(out)
    for k in steps
        input = inputs(run,k,tables,root)
        base = nothing
        for (n,a,f) in cases
            t = @timed frozen(input,tables,n,a,f)
            y = t.value
            isnothing(base) && (base=y)
            scale = sum(abs,base.net)
            delta = y.net-base.net
            row = (;step=k,sha=input.sha,n,a,f,y.result.niters,y.result.rays,y.result.bins,
                y.escape,y.absorbed,gap=(sum(y.net)-y.escape)/sum(abs,y.net),
                shift=(y.escape-base.escape)/abs(base.escape),L1=sum(abs,delta)/scale,
                peak_shell=argmax(abs.(delta)))
            Experiment.append_row(joinpath(out,"transfer.csv"),row)
            for i in eachindex(delta)
                shell = (;step=k,n,a,f,i,loss=y.net[i])
                if quadrature
                    shell = (;shell...,gas_loss=y.gas_loss[i],continuum=y.continuum[i])
                end
                Experiment.append_row(joinpath(out,"shells.csv"),shell)
            end
            println((;k,n,a,f,t.time,row.shift,row.L1,row.gap))
            flush(stdout)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && study(ARGS)
