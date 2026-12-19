# Compare the thermal impulse, force and angular storage under mesh
# refinement. An initially isotropic lab bath illuminates a smooth
# temperature perturbation. Fixed total opacity, homologous inflow.
include("background_balance.jl")
using Titan.Trbdf2: advance_step!
using Titan.NewtonKrylov: NKWorkspace
using Titan.EnergyLedger: check_trbdf2_energy
import Titan.TimeRays as Rays

function transition(n,tau)
    (;st,cfg,bc,E,radius) = bath_state(n,tau,-1e5,true;transient_ir=true)
    # T⁴ rises to twice the bath at the origin and joins the bath at R.
    st.T .*= (2 .- (((1:n).-0.5)./n).^2).^0.25
    L = EqLayout(cfg)
    work() = NKWorkspace(L.neqn,n+1)
    nk = work()
    grid = Rays.disk(st.r)
    st.dt_next = radius/C_LIGHT/20
    stage = copy(st)
    backup = nothing
    result = NamedTuple[]
    for step in 1:3
        before = copy(st)
        res = advance_step!(st,nk,cfg,bc,L;st_g_out=stage)
        res.ok && res.mode==:trbdf2 || error("Failed step for n=$n tau=$tau: $res")
        if step == 1
            backup = mktempdir() do dir
                path = joinpath(dir,"checkpoint.h5")
                save_checkpoint(path,st,cfg)
                saved,settings = load_checkpoint(path)
                isequal(st,saved) && cfg==settings || error("Failed checkpoint")
                saved
            end
        elseif step == 2
            repeat = advance_step!(backup,work(),cfg,bc,L)
            repeat.ok && isequal(st,backup) || error("State changed across restart")
        end
        audit = check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used)
        mean = Rays.moments!(Rays.field(grid,st.ir_history),grid)
        gap = @. (st.E[1,:]-E)+st.ir_lo-mean
        peak,k = findmax(abs,gap)
        row = (;n,tau,tau_cell=tau/n,step,dt=st.dt,age=st.time,
               peak_gap=peak/E,zone=k,signal=maximum(abs,mean)/E,
               flux=st.F[1,n÷2+1]/(C_LIGHT*E),u=st.u[n÷2+1],
               energy_defect=audit.imbalance/(sum(grid.volume)*E),res.niters)
        all(isfinite,values(row)) || error("Nonfinite impulse")
        push!(result,row)
    end
    result
end

function report_transition()
    header = true
    for tau in (0.08,4.,8.,64.,512.), n in (8,16,32)
        for row in transition(n,tau)
            header && println(join(keys(row),','))
            header = false
            println(join(values(row),','))
        end
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    report_transition()
end
