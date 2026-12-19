# Frozen gas, fixed mesh and constant grey opacity. The two implicit
# intervals have precisely the BE form at the TR midpoint and BDF
# endpoint. This tests those equations and their history, without
# the gas update, adaptive error control or chemistry.
include("ir_front.jl")

function extrapolate_radiation(a,b,weight)
    y = copy(b)
    @. y.E = b.E + weight*(b.E-a.E)
    @. y.F = b.F + weight*(b.F-a.F)
    Rays.extrapolate!(y.ir_history,a.ir_history,b.ir_history,weight)
    y
end

function tr_front(sizes=(16,32,64,128,256))
    core = 100.
    header = true
    for tau in (4.,16.), rate in (4,8,16)
        reference = map(1:rate) do step
            discrete,physical = front_reference(tau,core,rate,step,32;tr=true)
            a,b = front_reference(tau,core,rate,step,16;tr=true)
            (;discrete,physical,quad=max(abs(a-discrete),abs(b-physical)))
        end
        for n in sizes
            (;st,E) = bath_state(n,tau,0.,false;transient_ir=true)
            for step in 1:rate
                mid,tr = sphere(n,tau;core,history=st,rate=2rate/GAMMA)
                stage = extrapolate_radiation(st,mid,1.)
                h = stage.ir_history
                min_stage = minimum(((E+h[i,j])+h[i,j+2])/E for i in axes(h,1),j in 1:2)
                # A physical stage can go negative on extrapolation.
                # Never pass a failed stage to the next solve.
                tr.min_I>=0 && min_stage>=0 || error("Invalid TR stage at $n $tau $rate $step")
                history = extrapolate_radiation(st,stage,B_BDF)
                st,result = sphere(n,tau;core,history,rate=rate/C2)
                row = (;n,tau,core,rate,step,time=step/rate,reference[step]...,min_stage,
                       mid_min=tr.min_I,mid_gap=tr.gap,mid_energy=tr.energy_row,
                       mid_flux=tr.flux_row,result...)
                header && println(join(keys(row),','))
                header = false
                println(join(values(row),','))
                all(isfinite,values(row)) && result.min_I>=0 || error("Invalid BDF stage")
            end
            flush(stdout)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && tr_front()
