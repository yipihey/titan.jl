# Test-only extension to the bounded scalar face. Preserve the donor's
# total baryon fraction without renormalizing the accepted cell states.
include("graded_face.jl")
using Titan.Composition: AA
const JOINT_TRIALS = ("balanced","refined","guard","guardfine")

function balanced_faces!(face,Y,r,rc,u,n)
    @assert size(Y,1)==length(AA)
    @inbounds for j in 2:n
        k = value(u[j])>=0 ? j-1 : j
        gain = loss = zero(eltype(face))
        for i in eachindex(AA)
            f = graded_face(view(Y,i,:),r,rc,u[j],j,n)
            face[i,j] = f
            change = AA[i]*(f-Y[i,k])
            if value(change)>0
                gain += change
            elseif value(change)<0
                loss -= change
            end
        end
        # Both sums vanish for uniform data or a donor at an extremum
        # in every isotope. Choose the donor derivative in that case.
        if value(gain)==0 || value(loss)==0
            for i in eachindex(AA)
                face[i,j] = Y[i,k]
            end
            continue
        end
        shrink_gains = value(gain)>value(loss)
        big,small = shrink_gains ? (gain,loss) : (loss,gain)
        # Use a convex combination evaluated from the nearer end.
        # In particular, preserve small abundances when small ≈ big.
        w = small/big
        complement = (big-small)/big
        for i in eachindex(AA)
            delta = face[i,j]-Y[i,k]
            if shrink_gains ? value(delta)>0 : value(delta)<0
                face[i,j] = value(w)<0.5 ? Y[i,k]+w*delta : face[i,j]-complement*delta
            end
        end
    end
    face
end

function install_balanced()
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("ab99813c5e85e0c77ba8e10ca8a8fe4ff95ccf799107ad8219a04f8ed4df6f50",),
        "@noinline function _residual_core!(",[
        "Ys_row = rws.row_z" =>
        """Ys_row = rws.row_z
        joint = cfg.mesh.mode == :lagrangian ? nothing :
            Main.balanced_faces!(Matrix{T}(undef,ny,nb),Yθ,rθ,rcθ,ur,nz)""",
        "vanleer_face(Ys_row, rθ, rcθ, ur[j], j, nz)" => "joint[i,j]"])
end

function isotope_projection()
    # Change only the extension of the floor mask to trace isotopes
    # above the guard. Keep the physical positivity map and merit.
    for name in ("_apply_active_floor_projection!","_augment_active_floor_mask!")
        change_method(Titan.NewtonKrylov,"src/solver/ActiveSet.jl",
            ("f6c8a0d87e44584ffaa28ffedaf137c8610ec927a4f8a7ca96170fbfa12468ea",),
            "function "*name*"(",["has_ext ? old.Y_nuc[i, k] : nothing" => "nothing"])
    end
end
