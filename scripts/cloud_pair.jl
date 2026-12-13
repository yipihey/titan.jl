# Instantaneous response to exchanging heat across the first face.
# Compare fixed volumes with a face displacement that preserves the
# gas pressure jump to first order. No change to accepted states.
include("cloud_thermal.jl")
using Titan.MeshMotion: zone_volume
using LinearAlgebra: dot, norm, cond

function pair_response(sample,base,h)
    0<h<1 || error("Invalid fractional perturbation")
    all(>(0),base.p) && all(>(0),base.vol) && all(>(0),base.dm) ||
        error("Expected positive gas pressures, volumes and masses")
    # Coordinates are fractional changes in T₁ and T₂ and a volume
    # transfer in units of the smaller volume. Scale both heat rows
    # by the same energy so the input represents equal opposite heat.
    energy = minimum(base.p .* base.vol)
    pressure = maximum(base.p)
    rows = zeros(3,3)
    flux,drive,loss,area = (zeros(3) for _ in 1:4)
    for j in 1:3
        lo,hi = sample(j,-h),sample(j,h)
        # Reconstruct densities from the conserved masses. Allow one
        # division and one multiplication rounding in their round trip.
        for endpoint in (lo,hi)
            all(abs.(endpoint.dm-base.dm) .<= 2 .* eps.(base.dm)) || error("Mass changed")
        end
        dp = hi.p-lo.p
        dq = base.dm .* (hi.e-lo.e) + base.p .* (hi.vol-lo.vol)
        rows[1:2,j] = dq/(2h*energy)
        rows[3,j] = (dp[1]-dp[2])/(2h*pressure)
        # Positive response adds heat to the inner shell. Differentiate
        # both the outward flux and the area of the displaced face.
        flux[j] = -base.area*(hi.flux-lo.flux)/(2h*energy)
        drive[j] = -base.area*(hi.drive-lo.drive)/(2h*energy)
        loss[j] = base.area*(hi.loss-lo.loss)/(2h*energy)
        area[j] = -base.flux*(hi.area-lo.area)/(2h*energy)
    end
    rhs = [1.,-1.,0.]
    fixed = [rows[1:2,1:2] \ rhs[1:2]; 0.]
    free = rows \ rhs
    rate = dot(flux+area,free)
    (;fixed_rate=dot(flux,fixed),rate,drive_rate=dot(drive,free),
      loss_rate=dot(loss,free),area_rate=dot(area,free),
      T1_fraction=free[1],T2_fraction=free[2],dV_fraction=free[3],
      energy_erg=energy,condition=cond(rows),closure=norm(rows*free-rhs,Inf))
end

function probe_pair(s,cfg,bc,L,sink)
    base = thermal_sample(s,cfg,bc,L,2)
    base.flux == sink[:F_conv][2] || error("Endpoint flux mismatch")
    scratch = deepcopy(s)
    function sample(j,x)
        if j==3
            # Move only the shared face. The outer radius and both
            # enclosed masses are unchanged. Use the realized volumes.
            scratch.r[2] = s.r[2]*cbrt(1+x*minimum(base.vol)/base.vol[1])
            for k in 1:2
                scratch.rho[k] = base.dm[k]/zone_volume(scratch.r[k],scratch.r[k+1],true)
            end
        else
            scratch.T[j] = s.T[j]*(1+x)
        end
        try
            thermal_sample(scratch,cfg,bc,L,2)
        finally
            scratch.r[2] = s.r[2]
            for k in 1:2
                scratch.T[k],scratch.rho[k] = s.T[k],s.rho[k]
            end
        end
    end
    # Same two changes as the earlier fixed-volume check, then halve again.
    records = map((2.0^-12,2.0^-13,2.0^-14)) do h
        stats = pair_response(sample,base,h)
        row = (;step=s.step,time_s=s.time,dt_s=s.dt,crossing_s=base.crossing,
               T1_K=s.T[1],T2_K=s.T[2],p1=base.p[1],p2=base.p[2],flux=base.flux,h,stats...)
        all(isfinite,values(row)) || error("Nonfinite response at step $(s.step)")
        row
    end
    isequal(s,scratch) || error("Perturbation changed another field")
    records
end

function pair_history(root,manifest,out,steps)
    trial_replay(root,manifest,out,steps,2) do s,cfg,bc,L,sink
        for row in probe_pair(s,cfg,bc,L,sink)
            Experiment.append_row(joinpath(out,"pair.csv"),row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=4 || error("Expected RUN MANIFEST NEW_OUT STEP [STEP ...]")
    pair_history(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
end
