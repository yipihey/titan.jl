# Cross each saved step sequence with each spatial mesh for the
# linear diagnostic. The nonlinear solutions retain their own steps.
include("acoustic.jl")

function trial(root,pin,last)
    verify_cloud_inputs(root,pin,0:last)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    state(k) = archived_cloud_state(root,cfg,k)
    first = state(0)
    final = state(last)
    dts = [state(k).dt for k in 1:last]
    @assert all(>(0),dts) && Float64(sum(BigFloat.(dts)))==final.time && final.time_lo==0
    verify_cloud_inputs(root,pin,0:last)
    (;first,final,dts,model=modes(first,cfg,bc))
end

function comparison(data,labels,path)
    @assert length(data)==length(labels) && !ispath(path)
    t = data[1].final.time
    @assert all(x->x.final.time==t,data)
    for run in eachindex(data)
        (;model,first,final) = data[run]
        k = first.nz==200 ? 119 : 237
        exact = response(model,k,cis.(model.omega.*t)).total
        for (clock,test) in enumerate(data)
            z = ones(ComplexF64,first.nz-1)
            for h in test.dts
                z .*= amplification.(model.omega.*h)
            end
            c = response(model,k,z)
            realspace = direct(model,test.dts)[k]
            measured = run==clock ? final.u[k+1] : missing
            row = (;run=labels[run],clock=labels[clock],k,t,r_cm=first.r[k+1],measured,exact,realspace,c...)
            Experiment.append_row(path,row)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    a,b,c,out = ARGS
    pin(record) = joinpath("docs/verification/red/density",record,"fit/prefix.sha256")
    data = (trial(a,pin("settling/rays"),27),trial(b,pin("time"),33),trial(c,pin("space/wave"),36))
    @assert data[1].first.r==data[2].first.r==[0.;data[3].first.r[2:2:end]]
    @assert data[1].model.p==data[2].model.p && data[1].model.u==data[2].model.u
    mkdir(out)
    comparison(data,49:51,joinpath(out,"nested.csv"))
end
