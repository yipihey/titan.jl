# Exercise the direction restriction independently of Krylov roundoff.
# An exact linear solve can already produce zero changes on a fixed mesh.
@testset "Fixed grid directions" begin
    function check_faces(mode, inner, outer, fixed; centre=false, hydrostatic=false)
        cfg = TitanConfig(mesh=MeshConfig(mode=mode, regular_centre=centre),
                          hydro=HydroConfig(;hydrostatic))
        bc = BoundarySpec(inner_kind=inner, outer_kind=outer)
        L = EqLayout(cfg)
        st = SimState(3,cfg)
        st.r .= (0.0,1.0,2.0,3.0)
        old = (;r=copy(st.r))
        direction = ones(4 * L.neqn)
        expected = copy(direction)
        for j in fixed
            expected[(j-1)*L.neqn+L.ir] = 0.0
        end
        if st.u[1] == Titan.Residuals.inner_velocity(cfg, bc)
            expected[L.iu] = 0.0
        end
        u_out = Titan.Residuals.outer_velocity(bc)
        if u_out !== nothing && st.u[end] == u_out
            expected[3*L.neqn+L.iu] = 0.0
        end
        Titan.NewtonKrylov._restrict_grid_step!(direction,st,old,cfg,bc,L)
        @test isequal(direction,expected)
        # A displaced guess must still be able to correct its own radius.
        st.r[2] = nextfloat(st.r[2])
        fill!(direction,1.0)
        Titan.NewtonKrylov._restrict_grid_step!(direction,st,old,cfg,bc,L)
        @test direction[L.neqn+L.ir] == 1.0
    end
    check_faces(:eulerian,:wall,:inflow,1:4;centre=true)
    check_faces(:eulerian,:piston,:free,2:4)
    check_faces(:eulerian,:wall,:free,(1,);hydrostatic=true)
    check_faces(:eulerian,:wall,:inflow,(1,4);hydrostatic=true)
    for mode in (:lagrangian,:adaptive,:prescribed)
        check_faces(mode,:piston,:free,())
        check_faces(mode,:wall,:wall,(1,4))
        check_faces(mode,:inflow,:constant_p,(1,);centre=true)
    end
end
