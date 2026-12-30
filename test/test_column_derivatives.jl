module ColumnDerivativeChecks
using Test, Titan, ForwardDiff
import Titan.Residuals as R
using Titan.Constants: M_H, M_HE

function column_inputs(T, abundance_scale)
    r = T[0,1,3,6]
    x = repeat(T[0.1,0.2,0.3,0.05,0.1,0.2],1,3)
    Y = zeros(T,R.NNUC_NS,3)
    Y[R.I_P,:] .= 0.6
    Y[R.I_D,:] .= 0.001
    Y[R.I_HE3,:] .= 0.002
    Y[R.I_HE4,:] .= 0.098
    Y .*= transpose(abundance_scale)
    return r,x,Y
end

function columns(d,freeze,nuclear,inc_D; abundance_scale=ones(eltype(d),3))
    T = eltype(d)
    r,x,Y = column_inputs(T,abundance_scale)
    Y_nuc = nuclear ? Y : nothing
    a = ntuple(_->zeros(T,3),6)
    R.accum_lyman_cols!(a...,r,d,x,0.75,0.25,inc_D,freeze;Y_nuc)
    h2 = zeros(T,3)
    R._accum_h2_col!(h2,r,d,x,0.75,freeze;Y_nuc)
    vcat(a...,h2)
end

function band_column_bytes(a,r,d,x,Y)
    @allocated R.accum_lyman_cols!(a...,r,d,x,0.75,0.25,true,true;Y_nuc=Y)
end

@testset "Lyman columns with the full band derivative width" begin
    T = Titan.Constants._NKBandDual
    d = T[0.9,0.8,0.7]
    r,x,Y = column_inputs(T,ones(T,3))
    a = ntuple(_->similar(d),6)
    band_column_bytes(a,r,d,x,Y)
    @test band_column_bytes(a,r,d,x,Y) == 0
end

@testset "Column integrals and local preconditioner derivatives" begin
    d = [0.9,0.8,0.7]
    for nuclear in (false,true), inc_D in (false,true)
        X,Y = nuclear ? (0.602,0.398) : (0.75,0.25)
        doh = nuclear ? R._doh_from_yp_yd(0.6,0.001) : Titan.Composition.D_OVER_H
        factors = (X*(0.7-(inc_D ? 0.2doh : 0.0))/M_H,Y*0.65/M_HE,Y*0.3/M_HE)
        full = columns(d,false,nuclear,inc_D)
        for freeze in (false,true)
            f = v->columns(v,freeze,nuclear,inc_D)
            @test f(d) == full
            J = ForwardDiff.jacobian(f,d)
            for k in 1:3, j in 1:3
                for (group,factor) in enumerate(factors)
                    row = (group-1)*3+k
                    @test J[row,j] ≈ (j==k || (!freeze && j>k) ? j*factor : 0.)
                    @test J[row+9,j] ≈ (!freeze && j>k ? j*factor : 0.)
                end
                @test J[18+k,j] ≈ (!freeze && j>=k ? j*0.1X/M_H : 0.)
            end
            if !freeze
                @test J*d ≈ full
            end
            if nuclear
                # Uniform scaling of all isotope abundances within each cell
                # preserves D/H and has the same effect as scaling gas density.
                scaled = a->columns(eltype(a).(d),freeze,true,inc_D;abundance_scale=a)
                @test ForwardDiff.jacobian(scaled,ones(3)) ≈ J .* transpose(d)
            end
        end
    end
end
end
