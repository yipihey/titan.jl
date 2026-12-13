# Independent high-precision check of the innermost infrared luminosity.
# Use the exact same discrete geometry, incoming excess, old angular
# field, timestep and last scattering iterate as the Float64 sweep.
include("cloud_ir_history.jl")

function reference_power(grid,old,h,chi,source)
    setprecision(BigFloat,256) do
        invh = inv(BigFloat(h))
        function pass(I,k,history,tail)
            a = BigFloat(chi[k])+invh
            t = exp(-a*grid.length[k])
            S = (BigFloat(source[k])+(BigFloat(history[k])+tail[k])*invh)/a
            t*I+(1-t)*S
        end
        # Only annulus one crosses the first face. Its packed indices
        # are simply k. Start at the exterior with zero excess.
        I = BigFloat(0)
        for k in length(grid.volume):-1:2
            I = pass(I,k,old.inward,old.in_lo)
        end
        turn = pass(I,1,old.inward,old.in_lo)
        ret = pass(turn,1,old.outward,old.out_lo)
        Float64(grid.area[1]*(ret-I))
    end
end

function report_balance(path,io)
    function compare(step,dt_s,clock,g,old,out,absorb,source,h,direct_c,stats)
        ref = reference_power(g,old,h,stats.χ,stats.source)
        storage = g.volume[1]*out.change[1]/h
        emission = g.volume[1]*source[1]
        absorption = g.volume[1]*absorb[1]*out.energy[1]
        # Compare the two measures of storage on exactly the same fields.
        # The matching denominator is scale in the corresponding base row.
        rounded_gap = sum(abs(Rays.balance(g,out,absorb,source,h,k,out.energy[k]-old.energy[k]))
                          for k in eachindex(absorb))
        row = (;step,time_s=clock[1],time_lo_s=clock[2],dt_s,
               reference=C_LIGHT*ref,direct=C_LIGHT*direct_c[2],paired=C_LIGHT*out.power_c[2],
               storage=C_LIGHT*storage,source=C_LIGHT*emission,sink=C_LIGHT*absorption,rounded_gap)
        all(isfinite,values(row)) || error("Nonfinite comparison")
        step==1 && println(io,join(keys(row),","))
        println(io,join(values(row),","))
    end
    replay_ir(path,devnull;compare)
end

abspath(PROGRAM_FILE)==(@__FILE__) && report_balance(only(ARGS),stdout)
