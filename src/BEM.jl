#=
    Includes the BEM matrices and quadrature logic for magnetostatic simulations
    with the mixed FEM-BEM formulation
=#

println("Loading FEM-BEM logic")

# Map p1,2,3 triangle (x,y,z) in space to the reference triangle (eps, eta) 2D space
function mapRefT(p1::Vector{Float64}, # Original 3D triangle
                 p2::Vector{Float64}, # ... 
                 p3::Vector{Float64},
                 eps::Float64,  # Reference triangle coord  
                 eta::Float64)  # ...
    
    rx::Float64 = (1-eps-eta)*p1[1] + eps*p2[1] + eta*p3[1]
    ry::Float64 = (1-eps-eta)*p1[2] + eps*p2[2] + eta*p3[2]
    rz::Float64 = (1-eps-eta)*p1[3] + eps*p2[3] + eta*p3[3]
    return @SVector[rx, ry, rz]
end

function denseStiffnessMatrix(mesh::MESH, F::Vector{Float64}=ones(mesh.nt))
    #= 
        This is is the same as the FEM stiffness matrix, but using the dense Matrix
        data type instead of spzeros.
    =#
    A::Matrix{Float64} = zeros(mesh.nv,mesh.nv)

    b::Vector{Float64} = zeros(4)
    c::Vector{Float64} = zeros(4)
    d::Vector{Float64} = zeros(4)
    for k in 1:mesh.nt
        for i in 1:4
            _,b[i],c[i],d[i] = abcd(mesh.p, mesh.t[:,k], mesh.t[i,k])
        end
        nds = @view mesh.t[:, k]
        A[nds,nds] .+= mesh.VE[k]*(b*b' + c*c' + d*d')*F[k]
    end

    return A
end

function Bmatrix(mesh::MESH)
    B::Matrix{Float64} = zeros(mesh.nv, mesh.ns)
    for s in 1:mesh.ns
        nds = @view mesh.surfaceT[1:3, s]
        B[nds,s] .+= mesh.AE[s]/3
    end
    return B
end # BEM matrix Min

# FEM-BEM coupling Cmj (surface elements and mesh nodes)
function Cmatrix(mesh::MESH)

    # Gauss Quadrature weights and points
    weights, points = GaussQuadrature2D(4)
    
    C::Matrix{Float64} = zeros(mesh.ns, mesh.nv)
    for m in 1:mesh.ns
        nds_m = @view mesh.surfaceT[1:3, m]
        C[m, nds_m] .= 1.0/6.0 # phi/2 on the centroid of element 'm'
        
        # Centroid of element 'm'
        xm = @SVector [sum(mesh.p[1, nds_m])/3.0, 
                       sum(mesh.p[2, nds_m])/3.0, 
                       sum(mesh.p[3, nds_m])/3.0]

        for s in 1:mesh.ns
            nds_s = @view mesh.surfaceT[1:3, s]

            # Loop over quadrature points
            I = @MVector [0.0, 0.0, 0.0] # Integral for each node of the triangle 's'
            for q in 1:length(weights)

                # Map the quadrature points in the reference triangle to physical coordinates
                y::SVector = mapRefT(mesh.p[:, nds_s[1]],
                                     mesh.p[:, nds_s[2]],
                                     mesh.p[:, nds_s[3]],
                                     points[q,1], points[q,2])

                r::SVector = y-xm
                r_norm_3::Float64 = 4.0*pi*norm(r)^3

                # Value of the basis function for each node, at the quadrature points 
                phi = @SVector [1.0 - points[q, 1] - points[q, 2],
                                points[q, 1],
                                points[q, 2]]

                I +=  dot(r, mesh.normal[:, s])/r_norm_3 *weights[q] *mesh.AE[s] .* phi
            end # Loop over quadrature points

            C[m, nds_s] += I
        end # Loop over surface elements 's'
    end # Loop over surface elements 'm'

    return C
end # BEM matrix Mmj

# FEM-BEM coupling Dmn | surface elements <-> surface elements
function Dmatrix(mesh::MESH)

    # Gauss Quadrature weights and points
    weights, points = GaussQuadrature2D(4)

    D::Matrix{Float64} = zeros(mesh.ns, mesh.ns)
    for m in 1:mesh.ns
        nds_m = @view mesh.surfaceT[1:3, m] # Nodes of the surface triangle 'm'
        
        # Centroid of element 'm'
        xm = @SVector [sum(mesh.p[1, nds_m])/3.0, 
                       sum(mesh.p[2, nds_m])/3.0, 
                       sum(mesh.p[3, nds_m])/3.0]

        for n in 1:mesh.ns
            nds_n = @view mesh.surfaceT[1:3, n]                   # Nodes of the surface triangle 'n'

            # Loop over quadrature points
            I = 0.0
            for q in 1:length(weights)

                # Map the quadrature points in the reference triangle to physical coordinates
                y::SVector = mapRefT(mesh.p[:, nds_n[1]],
                                     mesh.p[:, nds_n[2]],
                                     mesh.p[:, nds_n[3]],
                                     points[q,1], points[q,2])

                I +=  1.0/norm(y-xm) *weights[q]
            end # Loop over quadrature points

            D[m, n] +=  I/(4.0*pi) * mesh.AE[n]
        
        end # Loop over triangles 'n'
    end # Loop over triangles 'm'

    return D
end # BEM matrix Mmn

function surface2element(mesh::MESH,nds_j)
    k::Int32 = 0
    for ik in 1:mesh.nt
        nds = mesh.t[:,ik]
        inside::Vector{Bool} = Vector{Bool}(undef,3)
        for i in 1:length(nds_j)
            inside[i] =  nds_j[i] in nds ? true : false
        end
        if all(inside)
            k = ik
            println("Found the element that contains the surface triangle")
            break
        end
    end

    return k
end

println("Done loading FEM-BEM logic")
