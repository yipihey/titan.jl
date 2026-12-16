# Test which pathways the archived LW pulse actually probes, at the
# unmodified gas composition, column and temperature of checkpoint 170.
include("compare_molecular_inventory.jl")
using Test

function pulse_response(path)
    base=TOML.parsefile(joinpath(RESTART,"contract.toml"))
    (;st,cfg)=native_trial(joinpath(RESTART,"through170"),170,base)
    ref=joinpath(RESTART,"through180/pulse")
    pulse,c=load_checkpoint(joinpath(ref,"angular/initial.h5"))
    @assert cfg==c && st.nz==100
    proof=copy(pulse)
    proof.E[3,:].=st.E[3,:]
    @assert isequal(st,proof)
    pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
    @assert pt.g_lw==3 && pt.g_opt==2
    # These checks document a coverage gap in this version of the table.
    # Revisit the result when higher-energy cross sections become available.
    nodes(g)=pt.g_start[g]:pt.g_start[g+1]-1
    @test !isempty(nodes(3)) && all(iszero,pt.σ_hm[nodes(3)])
    @test any(>(0),pt.σ_hm[nodes(2)])
    dt=st.dt_next
    outer=0.
    saved=readlines(joinpath(IONS,"../dose/pulse.csv"))
    @assert length(saved)==st.nz+1
    for k in st.nz:-1:1
        x=inputs(st,cfg,pt,k,outer)
        (;T,d,E,b)=x
        outer+=d.nH2*x.interval[3]
        injected=view(pulse.E,:,k)
        change=injected[3]-E[3]
        @assert change>=0
        # A control with the same added energy in the neighbouring group
        # tests that the target rate is responsive where data exist.
        optical=copy(E)
        optical[2]+=change
        response(field)=MI.evaluate(T,d,field,b,pt,true,d.nH,d.ne)
        cold=response(E)
        lit=response(injected)
        opt=response(optical)
        @test isequal(lit.ions,cold.ions)
        q=Net._neutral_h2(T,d,d.nH,d.ne,cold.eq,E,pt,outer,cold.ions.Btot,Float64)
        direct=dt*q.c_lw_eff*change
        row=split(saved[k+1],',')
        @assert parse(Int,row[1])==k && parse(Float64,row[2])==dt
        @test isapprox(direct,parse(Float64,row[4]);rtol=64eps())
        detach(a)=dt*(a.ions.Γ_hm_eff-cold.ions.Γ_hm_eff)
        @test detach(opt)>=0
        if k==99
            @test direct>0 && detach(opt)>0 && opt.ions.nHm<cold.ions.nHm
        end
        Experiment.append_row(path,(;k,T,dt,change,direct,detach_lw=detach(lit),
            detach_opt=detach(opt),hm_opt=opt.ions.nHm/cold.ions.nHm-1))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 && !ispath(only(ARGS)) || error("Expected a new CSV path")
    @testset "LW pulse and molecular photodetachment coverage" pulse_response(only(ARGS))
end
