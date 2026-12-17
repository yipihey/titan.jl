# Passive audit. Compare the re-evaluation at the line check with
# the residuals the solver saved before the last transfer.
include("native_lw_matched.jl")

const records = Dict{Int,Any}()
function check_moments!(st,old,cfg,bc,dt,theta,grid,iteration::Int)
    L=Experiment.check_layout(st,cfg)
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    sc=compute_scales(st,cfg;dt)
    data=(;rows=copy(sink[:residual]),mass=copy(sink[:dm]),cs=copy(sink[:cs]),
        combined=copy(sc.rad_therm),dt,theta,iteration)
    pass=invoke(check_moments!,NTuple{8,Any},st,old,cfg,bc,dt,theta,grid,iteration)
    pass && (records[solve_id[]]=data)
    pass
end

function Experiment.radiation_budget(st,L,lines,res::NamedTuple)
    native=invoke(Experiment.radiation_budget,NTuple{4,Any},st,L,lines,res)
    @assert res.mode==:trbdf2
    for (id,actual) in ((solve_id[]-1,lines.midpoint_rows),(solve_id[],lines.endpoint_rows))
        a=records[id]
        @assert a.rows==actual
        h=a.theta==0.5 ? a.dt*(1+Titan.Trbdf2.B_BDF) : a.dt
        for k in 1:st.nz
            offset=(k-1)*L.neqn
            rad=sum(actual[offset+idx_E(L,g)] for g in 1:L.ng)
            gas=actual[offset+L.it]-(a.combined[k] ? rad : 0.)
            acoustic=a.mass[k]*a.cs[k]^2
            Experiment.append_row(joinpath(destination[],"power.csv"),
                (;step=st.step,id,k,iteration=a.iteration,combined=a.combined[k],gas=h*gas,
                  continuum=h*rad,acoustic,ratio=gas*a.dt/acoustic))
        end
    end
    native
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_midpoint(ARGS[1];recouple=true)
    Base.invokelatest(matched_trial,ARGS...;split=true)
end
