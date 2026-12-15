# Independent endpoint evaluations of the existing convection law. Select
# each adjacent temperature from the reference or comparison snapshot.
# No perturbed state is advanced, saved, or used to initialize another.
include("cloud_contrast.jl")
include("replay_tables.jl")

function face_sample(st,cfg,bc,L,k)
    (;old,w,power) = gas_endpoint(st,cfg,bc,L,k)
    z = contrast_row(st,cfg,bc,w,k)
    m = old.dm[k]
    left = face_area(st.r[k],true)*w.F_conv[k]
    right = face_area(st.r[k+1],true)*w.F_conv[k+1]
    (;T_in=st.T[k],T_out=st.T[k+1],m,rho=st.rho[k],e=old.e_int[k],
      cp_in=w.cp_z[k],cp_out=w.cp_z[k+1],z.delta,z.speed,z.ell,z.sup,
      loss=2*z.U*z.speed/z.a,z.flux,left,right,conv=(left-right)/m,
      gas_without_lines=power[k]/m)
end

function face_history(io,tables,root,pin,first,last,k)
    first < last || error("Need two or more endpoints")
    ref = nothing
    pinned_snapshots(tables,root,pin,first:last) do s,cfg,bc,L
        1 < k < s.nz || error("Need two interior faces")
        if s.step == first
            ref = s
        end
        @assert ref.r == s.r
        # Bits select the donor T, neighbour T and rest of the state.
        for mask in 0:7
            x = copy(iszero(mask & 4) ? ref : s)
            x.T[k] = iszero(mask & 1) ? ref.T[k] : s.T[k]
            x.T[k+1] = iszero(mask & 2) ? ref.T[k+1] : s.T[k+1]
            v = face_sample(x,cfg,bc,L,k)
            all(isfinite,values(v)) || error("Nonfinite sample")
            row = (;step=s.step,zone=k,mask,v...)
            s.step == first && mask == 0 && println(io,join(keys(row),","))
            println(io,join(values(row),","))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    face_history(stdout,ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
end
