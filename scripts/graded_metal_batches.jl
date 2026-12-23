# Verify uncorrected Metal moments before the CPU iterations can hide
# a batch indexing error. Include partial final batches and buffer reuse.
include("graded_metal_predictor.jl")

payload(x::AbstractArray) = length(x)*sizeof(eltype(x))
payload(x::NamedTuple) = sum(payload,values(x))

function batches(lit,root,out,steps...)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for step in parse.(Int,steps)
        input = inputs(root,step,tables,lit)
        (;x,spectrum,st) = input
        grid = HL._grid(x.T,x.u,2)
        rays = HL._rays(x.r,x.u,1)
        nz = st.nz
        volume = [Titan.MeshMotion.zone_volume(x.r[i],x.r[i+1],true) for i in 1:nz]
        coeff = HL._coefficients(tables.model,x.T,x.T_cmb;spectral=true)
        HL._update_lines!(coeff,tables.model,st.h2_pops,x.n[2])
        ws = HL.H2ALIWorkspace(nz,tables.model)
        peak = profile_peak(grid,rays)
        reference = nothing
        for nr in unique(min.(nz,[nz,64,32,16,7]))
            buf = workspace(ws.ntrans,nz,length(grid.v),nr)
            device = payload(buf.device)+payload(buf.I)+payload(buf.B)+payload(buf.J)
            host = payload(buf)-device
            for pass in 0:3
                tm = @timed predict!(buf,ws,coeff,rays,grid,spectrum,volume)
                if isnothing(reference)
                    maximum(buf.profile)==peak || error("Profile scale mismatch")
                    reference = (copy(ws.β_eff),copy(ws.J_eff))
                end
                bits(ws.β_eff)==bits(reference[1]) && bits(ws.J_eff)==bits(reference[2]) ||
                    error("Batch mismatch at step $step for $nr rays")
                pass==0 && continue
                row = (;step,input.sha,nz,nb=length(grid.v),nt=ws.ntrans,nr,pass,device,host,
                    wall_s=tm.time,bytes=tm.bytes,compile_s=tm.compile_time,
                    beta=bytes2hex(sha256(reinterpret(UInt8,vec(ws.β_eff)))),
                    external=bytes2hex(sha256(reinterpret(UInt8,vec(ws.J_eff)))))
                Experiment.append_row(joinpath(out,"batches.csv"),row)
            end
            println((;step,nr,device,host))
            flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && batches(ARGS...)
