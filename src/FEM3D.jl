# Finite element method logic for 3D tetrahedral meshes

# Linear nodal elements, defined on each node of each element
struct LagrangeElements
    a::Matrix{Float64} # 4 nodes by 'nt' elements
    b::Matrix{Float64} # ...
    c::Matrix{Float64}
    d::Matrix{Float64}
end

# Curl of the Nedelec shape elements
struct CurlNedelec
    x::Matrix{Float64} # 6 by 'mesh.nt' (each elemnt has 6 edges)
    y::Matrix{Float64} # ...
    z::Matrix{Float64}
end

# 3D linear basis function
function abcd(p::Matrix{Float64}, nds::Vector{Int32}, nd::Int32)
    # n1,n2,n3 = nodes[nodes .!= nd]

    n1::Int32 = 0
    n2::Int32 = 0
    n3::Int32 = 0
    for i in nds
        if i != nd 
            if n1 == 0
                n1 = i
            elseif n2 == 0
                n2 = i
            elseif n3 == 0
                n3 = i
            end
        end
    end

    M = @SMatrix [1.0 p[1, nd] p[2, nd] p[3, nd];
                  1.0 p[1, n1] p[2, n1] p[3, n1];
                  1.0 p[1, n2] p[2, n2] p[3, n2];
                  1.0 p[1, n3] p[2, n3] p[3, n3]]

    r::SVector = M \ @SVector[1;0;0;0]

    return r
    # return r[1],r[2],r[3],r[4] # a b c d
end # Basis function coef.


# Build and return the lagrange elements struct
function get_lagrange_elements(mesh::MESH)
    P1a::Matrix{Float64} = zeros(4, mesh.nt)
    P1b::Matrix{Float64} = zeros(4, mesh.nt)
    P1c::Matrix{Float64} = zeros(4, mesh.nt)
    P1d::Matrix{Float64} = zeros(4, mesh.nt)
    for k in 1:mesh.nt
        for i in 1:4
            P1a[i, k], P1b[i, k],
            P1c[i, k], P1d[i, k] = abcd(mesh.p, mesh.t[:, k], mesh.t[i, k])
        end
    end

    P1 = LagrangeElements(P1a, P1b, P1c, P1d)
    return P1
end

# Compute the curl of the Nedelec functions on each edge and element pair
function get_nedelec_curl(mesh::MESH, P1::LagrangeElements)
    
    curlN = CurlNedelec(zeros(Float64, 6, mesh.nt), # x
                        zeros(Float64, 6, mesh.nt), # y
                        zeros(Float64, 6, mesh.nt)) # z

    for k in 1:mesh.nt
        nds = mesh.t[1:4, k] # Nodes of the linear volume element
        for i in 1:6 # For each edge of the tetrahedron
            
            # Global node labels of current edge
            ndi, ndj = NodesFromLocalEdge(mesh, k, i)

            # Length of edge
            edgeLength = norm(mesh.p[1:3, nds[ndj]] - mesh.p[1:3, nds[ndi]])

            # Curl element from Lagrange element
            curlN.x[i, k] = 2.0*edgeLength * (P1.c[ndi, k]*P1.d[ndj, k] - P1.d[ndi, k]*P1.c[ndj, k])
            curlN.y[i, k] = 2.0*edgeLength * (P1.d[ndi, k]*P1.b[ndj, k] - P1.b[ndi, k]*P1.d[ndj, k])
            curlN.z[i, k] = 2.0*edgeLength * (P1.b[ndi, k]*P1.c[ndj, k] - P1.c[ndi, k]*P1.b[ndj, k])
        end
    end # Loop over the volume element labels

    return curlN
end

# 3D quadratic basis function
function quadraticBasis(mesh::MESH, nds::AbstractVector, nd::Integer)

    # f(x,y,z) = S[1] + S[2]*x + S[3]*y + S[4]*z 
    #          + S[5]*x^2 + S[6]*x*y + S[7]*x*z
    #          + S[8]*y^2 + S[9]*y*z + S[10]*z^2

    nodes = nds[nds .!= nd] # All other nodes of the element

    # x y z coordinates on the order 'nd' then the other 'nodes'
    xo = @view mesh.p[1, [nd; nodes]]
    yo = @view mesh.p[2, [nd; nodes]]
    zo = @view mesh.p[3, [nd; nodes]]

    S::Vector{Float64} = [ones(10) xo yo zo xo.^2 xo.*yo xo.*zo yo.^2 yo.*zo zo.^2]\ [1.0; zeros(9)]

    return S
end

# Sparse, global stiffness matrix
function stiffnessMatrix(mesh::MESH, f::Vector{Float64}=ones(mesh.nt))
    A = spzeros(mesh.nv,mesh.nv)

    # Local stiffness matrix
    Ak::Matrix{Float64} = localStiffnessMatrix(mesh,f)

    # Update sparse global matrix
    n = 0
    for i in 1:4
        for j in 1:4
            n += 1
            A += sparse(mesh.t[i,:],mesh.t[j,:],Ak[n,:],mesh.nv,mesh.nv)
        end
    end

    return A
end # Sparse, global stiffness matrix

# Local stiffnessmatrix in 100% Julia
function localStiffnessMatrix(mesh::MESH, f::Vector{Float64}=ones(mesh.nt))
    Ak::Matrix{Float64} = zeros(4*4,mesh.nt)
    b::Vector{Float64} = zeros(4)
    c::Vector{Float64} = zeros(4)
    d::Vector{Float64} = zeros(4)
    aux::Matrix{Float64} = zeros(4,4)
    
    for k in 1:mesh.nt
        for i in 1:4
            _, b[i], c[i], d[i] = abcd(mesh.p, mesh.t[:,k], mesh.t[i, k])
        end
        aux = mesh.VE[k]*f[k]*(b*b' + c*c' + d*d')
        Ak[:,k] = aux[:] # vec(aux)
    end

    return Ak
end # Local stiffnessmatrix in 100% Julia

# Tangential stiffness matrix for Newton Iteration
function tangentialStiffnessMatrix(mesh::MESH, H_vec::Matrix{Float64}, dmu::Vector{Float64})

    At = spzeros(mesh.nv,mesh.nv)
    Ak::Matrix{Float64} = zeros(16, mesh.nt)
    b::Vector{Float64} = zeros(4)
    c::Vector{Float64} = zeros(4)
    d::Vector{Float64} = zeros(4)
    aux::Matrix{Float64} = zeros(4,4)

    for k in 1:mesh.nt
        
        for i in 1:4
            _,b[i],c[i],d[i] = abcd(mesh.p, mesh.t[:,k], mesh.t[i,k])
        end

        H::Float64 = norm(H_vec[:, k])
        
        for i in 1:4
            for j in i:4
                aux[i,j] = mesh.VE[k]*dmu[k]/H *
                           (H_vec[1, k]*b[i] + H_vec[2, k]*c[i] + H_vec[3, k]*d[i]) *
                           (H_vec[1, k]*b[j] + H_vec[2, k]*c[j] + H_vec[3, k]*d[j])
            
                aux[j,i] = aux[i,j]
            end
        end

        Ak[:,k] = aux[:] # vec(aux)
    end

    # Update sparse global matrix
    n = 0
    for i in 1:4
        for j in 1:4
            n += 1
            At += sparse(mesh.t[i,:],mesh.t[j,:],Ak[n,:],mesh.nv,mesh.nv)
        end
    end

    return At
end # Newton iteration matrix

# Updates the Newton-Raphson iteration with a line search
# where the full step size is reduced to minimize the new residue
function lineSearch(u, du, A, RHS, minStep::Float64=1e-4)
    # Update the solution with a weight: u_new = u + alf*du
    alf = 1.0 # Initial weight (full step)

    # Residual before update of u
    residual_old = norm(RHS - A*u) 

    # New solution trial
    u_trial = u + du
    residue = norm(RHS - A*u_trial)
    
    # Reduce the step size until the new solution is more accurate than the old solution
    while residue > residual_old && alf > minStep
        alf *= 0.9 # Reduce the size of the weight by 10 %
        
        # New trial solution
        u_trial = u + alf*du
        residue = norm(RHS - A*u_trial)
    end
    
    # Update the solution
    if alf < minStep
        # Don't update u otherwise it will increase the residue
        println("Warning: 'lineSearch' could not decrease the residue further")
    else
        u .= u_trial
    end

    return residue
end # Adapt the N-R step size based on the residual

# Local stiffness matrix with Nedelec shape elements
function nedelecLocalStiffness(mesh::MESH, P1::LagrangeElements, curlN::CurlNedelec)

    # Local stiffness matrix
    Ak::Matrix{Float64} = zeros(36, mesh.nt) # 6x6 edges per volume element
    for k in 1:mesh.nt
        nds = @view mesh.t[:, k] # Nodes of the linear volume element

        n = 0
        # Update the stiffness matrix
        for i in 1:6 # For each edge of the tetrahedron
            for j in 1:6
                n += 1
                Ak[n, k] = mesh.VE[k]*( curlN.x[i,k]*curlN.x[j,k] + 
                                        curlN.y[i,k]*curlN.y[j,k] + 
                                        curlN.z[i,k]*curlN.z[j,k] )
                
            end
        end     # Loop over the edges of the element
        
    end # Loop over the volume element labels

    return Ak
end # Local stiffness matrix with Nedelec shape elements

# Nedelec stiffness matrix, CSC <Compressed Sparse Column>
# Returns the non-zero row and column id assoc. to the nedelec stiffness matrix
function csc_nedelec_stiffness(mesh::MESH)
    rowIDs::Vector{Int}   = zeros(36*mesh.nt) # 6 edges -> 6x6 interactions, for 'nt' elements
    colIDs::Vector{Int}   = zeros(36*mesh.nt)
    n = 0
    for i in 1:6
        for j in 1:6
            n += 1
            for k in 1:mesh.nt
                edge1 = mesh.local_edge_map[mesh.t[4+i, k]]
                edge2 = mesh.local_edge_map[mesh.t[4+j, k]]

                rowIDs[(n-1)*mesh.nt + k] = edge1
                colIDs[(n-1)*mesh.nt + k] = edge2
            end
        end
    end # Compressed sparse stiffness matrix indices

    return rowIDs, colIDs
end

function nedelecLocalTangentialStiffness(mesh::MESH, 
                                         P1::LagrangeElements,
                                         curlN::CurlNedelec,
                                         Bfield::Matrix{Float64}, # 3 by mesh.nt
                                         B::Vector{Float64}, # len = mesh.nt
                                         dnu::Vector{Float64} # d/dB (nu)
                                         )
    # Local tangential stiffness matrix
    Alocal::Matrix{Float64} = zeros(6, 6)    # For a single element
    Ak::Matrix{Float64} = zeros(36, mesh.nt) # For all elements
    for k in 1:mesh.nt

        # Update local tangential stiffness matrix
        for i in 1:6
            for j in i:6 # Force symmetry in the tangential stiffness matrix
                Alocal[i, j] = (curlN.x[i,k]*Bfield[1,k] + curlN.y[i,k]*Bfield[2,k] + curlN.z[i,k]*Bfield[3,k]) *
                               (curlN.x[j,k]*Bfield[1,k] + curlN.y[j,k]*Bfield[2,k] + curlN.z[j,k]*Bfield[3,k]) *
                               dnu[k]/B[k] * mesh.VE[k]

                Alocal[j, i] = Alocal[i, j] # At should be symmetric
            end
        end

        # Update local tangential stiffness matrix
        n = 0
        for i in 1:6
            for j in 1:6
                n += 1
                Ak[n, k] = Alocal[i, j]
            end
        end
    end # Loop over the volume element labels

    return Ak
end

# Global tangential stiffness matrix with Nedelec shape elements
function nedelecTangentialStiffness(mesh::MESH,
                                    P1::LagrangeElements,
                                    curlN::CurlNedelec,
                                    dnu::Vector{Float64},    # d/dB nu
                                    Bfield::Matrix{Float64}, # Vector field B
                                    B::Vector{Float64}       # Norm of B
                                    )
    
    # Global sparse tangential stiffness matrix
    Ak = nedelecLocalTangentialStiffness(mesh, P1, curlN, Bfield, B, dnu)

    # Update global sparse stiffness matrix
    At = spzeros(mesh.ne, mesh.ne)
    n = 0
    for i in 1:6
        edge1 = mesh.local_edge_map[mesh.t[4+i, :]]

        for j in 1:6
            edge2 = mesh.local_edge_map[mesh.t[4+j, :]]

            n += 1
            At += sparse(edge1, edge2, Ak[n, :], mesh.ne, mesh.ne)
        end
    end

    return At
end # Tangential stiffness matrix

# Lagrange multiplier technique
function lagrange(mesh::MESH)
    C::Vector{Float64} = zeros(mesh.nv)
    for k in 1:mesh.nt
        nds::AbstractVector{Int32} = @view mesh.t[:,k];   # Nodes of that element
        C[nds] .+= mesh.VE[k]/4
    end
    return C
end # Lagrange multiplier technique

# Boundary condition
function BoundaryIntegral(mesh::MESH,F::Vector{Float64},shell_id)
    RHS::Vector{Float64} = zeros(mesh.nv);
    for s in 1:mesh.ns

        # Only integrate over the outer shell
        if !(mesh.surfaceT[4,s] in shell_id)
            continue
        end
        
        RHS[mesh.surfaceT[1:3,s]] .+= dot(mesh.normal[:,s],F)*mesh.AE[s]/3;
    end

    return RHS
end # Boundary conditions

# 2D P2 triangle mass matrix. Used for 3D surface integral
function quadraticBoundaryMassMatrix(mesh::MESH, F::Vector{Float64} = ones(mesh.ns))

    # The surface triangles have 3 nodes and 3 mid-points (6 in total)
    Mk = 1/180 *[ 6 -1 -1  0 -4  0;
                 -1  6 -1  0  0 -4;
                 -1 -1  6 -4  0  0;
                  0  0 -4 32 16 16;
                 -4  0  0 16 32 16;
                  0 -4  0 16 16 32]
    
    # Initialize sparse mass matrix
    M = spzeros(mesh.nv, mesh.nv)
    for s in 1:mesh.ns
        nds = @view mesh.surfaceT[:, s]
        for i in 1:6
            for j in 1:6
                M[nds[i], nds[j]] += mesh.AE[s] * Mk[i, j] * F[s]
            end
        end
    end
    
    return M
end

function quadraticLocalStiffnessMatrix(mesh::MESH
                                       , S # Quadratic basis functions for every node and element
                                       , mu::Vector{Float64} = ones(mesh.nt) # Viscosity
                                      )
# S -> quadratic basis function. 10 by 10 by nt
# S[:, 1, 2] is the coef. of the basis function for the node 1 on
# the second tetrahedron

    Ak::Matrix{Float64} = zeros(100, mesh.nt)
    temp::Matrix{Float64} = zeros(10, 10)     # Local element wise stiffness matrix

    for k in 1:mesh.nt
        nds = @view mesh.t[:, k]

        for i in 1:10
            Si = @view S[:, i, k]
            
            for j in i:10
                Sj = @view S[:, j, k]

                # 10 node quadrature
                aux::Float64 = 0.0
                for n in 1:10

                    x::Float64 = mesh.p[1, nds[n]] 
                    y::Float64 = mesh.p[2, nds[n]] 
                    z::Float64 = mesh.p[3, nds[n]]
                    
                    dxi::Float64 = Si[2] + 2*Si[5] *x + Si[6]*y + Si[7]*z
                    dyi::Float64 = Si[3] + 2*Si[8] *y + Si[6]*x + Si[9]*z
                    dzi::Float64 = Si[4] + 2*Si[10]*z + Si[7]*x + Si[9]*y

                    dxj::Float64 = Sj[2] + 2*Sj[5] *x + Sj[6]*y + Sj[7]*z
                    dyj::Float64 = Sj[3] + 2*Sj[8] *y + Sj[6]*x + Sj[9]*z
                    dzj::Float64 = Sj[4] + 2*Sj[10]*z + Sj[7]*x + Sj[9]*y

                    aux += dxi*dxj + dyi*dyj + dzi*dzj
                end 
                aux /= 10

                temp[i,j] = aux * mu[k] * mesh.VE[k]
                temp[j,i] = temp[i,j] # Stiffness matrix is symmetric
            end
        end # Local element wise stiffness matrix

        # Update the local stiffness matrix
        Ak[:, k] = vec(temp)

    end # Local stiffness matrix

    return Ak

end # Quadratic order, element-wise stiffness matrix

function quadraticStiffnessMatrix(mesh::MESH, S, mu::Vector{Float64} = ones(mesh.nt))

    # Local stiffness matrix
    Ak = quadraticLocalStiffnessMatrix(mesh, S, mu)
    
    # Global stiffness matrix
    A = spzeros(mesh.nv, mesh.nv)
    n = 0
    for i in 1:10
        for j in 1:10
            n += 1
            A += sparse(mesh.t[i,:], mesh.t[j,:], Ak[n, :], mesh.nv, mesh.nv)
        end
    end

    return A

end

# Local element-wise divergence matrix
function localDivergenceMatrix(mesh::MESH, S)
    
    # Considering a combination of linear and quadratic Lagrange elements

    # S -> quadratic basis function. 10 by 10 by nt
    # S[:, 1, 2] is the coef. of the basis function for the node 1 on
    # the second tetrahedron

    # Local divergence matrix
    B1k::Matrix{Float64} = zeros(40, mesh.nt) # 4 by 10 by nt
    B2k::Matrix{Float64} = zeros(40, mesh.nt) # ...
    B3k::Matrix{Float64} = zeros(40, mesh.nt) # ...

    # Local Divergence matrix
    B1temp::Matrix{Float64} = zeros(4, 10) # Element wise matrix
    B2temp::Matrix{Float64} = zeros(4, 10) # ...
    B3temp::Matrix{Float64} = zeros(4, 10) # ...

    for k in 1:mesh.nt
        nds = @view mesh.t[:, k]

        for i in 1:4
            a, b, c, d = abcd(mesh.p, mesh.t[:, k], nds[i]) # Linear basis function
            
            for j in 1:10
                Sj = @view S[:, j, k]
                
                # 10 Node quadrature
                b1::Float64 = 0.0
                b2::Float64 = 0.0
                b3::Float64 = 0.0
                for n in 1:10

                    x::Float64 = mesh.p[1, nds[n]]
                    y::Float64 = mesh.p[2, nds[n]]
                    z::Float64 = mesh.p[3, nds[n]]

                    b1 -= (a + b*x + c*y + d*z)*                    # Linear
                          (Sj[2] + 2*Sj[5] *x + Sj[6]*y + Sj[7]*z)  # Quadratic
                    
                    b2 -= (a + b*x + c*y + d*z)*                    # Linear
                          (Sj[3] + 2*Sj[8] *y + Sj[6]*x + Sj[9]*z)  # Quadratic

                    b3 -= (a + b*x + c*y + d*z)*                    # Linear
                          (Sj[4] + 2*Sj[10]*z + Sj[7]*x + Sj[9]*y)  # Quadratic


                end # 10 node quadrature (quadratic nodes)

                # Element wise divergence matrix
                B1temp[i, j] = mesh.VE[k]*b1/10
                B2temp[i, j] = mesh.VE[k]*b2/10
                B3temp[i, j] = mesh.VE[k]*b3/10

            end # Quadratic nodes loop
        end # Linear nodes loop

        # Update local divergence matrix
        B1k[:, k] = vec(B1temp')
        B2k[:, k] = vec(B2temp')
        B3k[:, k] = vec(B3temp')
    
    end # Loop over the elements

    return B1k, B2k, B3k

end # Divergence matrix

function massMatrix(mesh::MESH)
    # Local mass matrix
    Mlocal::Matrix{Float64} = 1/20 * [2 1 1 1;
                                      1 2 1 1;
                                      1 1 2 1;
                                      1 1 1 2]; # 3D element-wise mass matrix

    Mk::Matrix{Float64} = zeros(16, mesh.nt)
    for k in 1:mesh.nt
        Mk[:,k] = mesh.VE[k]*Mlocal[:];
    end

    # Create the sparse global matrix
    M = spzeros(mesh.nv,mesh.nv)
    n = 0
    for i in 1:4
        for j in 1:4
            n += 1
            M += sparse(  mesh.t[i, :]
                        , mesh.t[j, :]
                        , Mk[n, :]
                        , mesh.nv, mesh.nv)
        end
    end

    return M
end

function quadraticMassMatrix(mesh::MESH, S, F::Vector{Float64}=ones(mesh.nt))

    weights, points = GaussQuadrature3D(4)
        
    # Local mass matrix
    Mlocal = zeros(100, mesh.nt)
    for k in 1:mesh.nt
        nds = @view mesh.t[:, k]
        vertices = mesh.p[:, nds[1:4]]  # Tetrahedron vertices
        
        # Jacobian matrix for affine transformation
        # J = [x2-x1, x3-x1, x4-x1; y2-y1, y3-y1, y4-y1; z2-z1, z3-z1, z4-z1]
        J11 = vertices[1, 2] - vertices[1, 1]
        J12 = vertices[1, 3] - vertices[1, 1]
        J13 = vertices[1, 4] - vertices[1, 1]
        J21 = vertices[2, 2] - vertices[2, 1]
        J22 = vertices[2, 3] - vertices[2, 1]
        J23 = vertices[2, 4] - vertices[2, 1]
        J31 = vertices[3, 2] - vertices[3, 1]
        J32 = vertices[3, 3] - vertices[3, 1]
        J33 = vertices[3, 4] - vertices[3, 1]
        
        # Element-wise matrix
        Mk = zeros(10, 10)
        for q in 1:length(weights) # Loop over quadrature points
            xi, eta, zeta = points[q, :]
            
            # Transform from reference to physical coordinates
            x = vertices[1, 1] + J11*xi + J12*eta + J13*zeta
            y = vertices[2, 1] + J21*xi + J22*eta + J23*zeta
            z = vertices[3, 1] + J31*xi + J32*eta + J33*zeta
            
            # Evaluate all basis functions at this quadrature point
            phi = zeros(10)
            for i in 1:10
                phi[i] = S[1, i, k] + S[2, i, k]*x + S[3, i, k]*y + S[4, i, k]*z 
                         + S[5, i, k]*x^2 + S[6, i, k]*x*y + S[7, i, k]*x*z
                         + S[8, i, k]*y^2 + S[9, i, k]*y*z + S[10, i, k]*z^2
            end
            
            # Accumulate to mass matrix
            w = weights[q] * mesh.VE[k]
            for i in 1:10
                for j in i:10
                    Mk[i, j] += w * phi[i] * phi[j] * F[k]
                    Mk[j, i] = Mk[i, j] # Symmetric matrix
                end
            end

        end # Quadrature
        
        # Store local mass matrix
        Mlocal[:, k] = Mk[:]
    
    end # Loop over elements
    
    # Assemble global sparse mass matrix
    M = spzeros(mesh.nv, mesh.nv)
    n = 0
    for i in 1:10
        for j in 1:10
            n += 1
            M += sparse(mesh.t[i, :], mesh.t[j, :], Mlocal[n, :], mesh.nv, mesh.nv)
        end
    end
    
    return M
end

function quadraticConvectionMatrix(mesh::MESH, 
                                   S, # Quadratic basis coeff. at each node and element (10 by 10 by mesh.nt)
                                   u::Matrix{Float64}, # Velocity field (3 by mesh.nv)
                                   F::Vector{Float64}=ones(mesh.nt))
    
    weights, points = GaussQuadrature3D(4)

    phi::Vector{Float64} = zeros(10)        # Shape function of each node, evaluated at the quadrature points
    gradPhi::Matrix{Float64} = zeros(3, 10) # Gradient of shape function, ...

    Clocal::Matrix{Float64} = zeros(100, mesh.nt) # Local matrix. 10x10 nodes per quadratic element
    for k in 1:mesh.nt
        nds = @view mesh.t[:, k]
        vertices = mesh.p[:, nds[1:4]] # Tetrahedron coordinates

        # Jacobian for affine transformation from reference to physical tetrahedron
        J11 = vertices[1, 2] - vertices[1, 1]  # x2 - x1
        J12 = vertices[1, 3] - vertices[1, 1]  # x3 - x1
        J13 = vertices[1, 4] - vertices[1, 1]  # x4 - x1
        J21 = vertices[2, 2] - vertices[2, 1]  # y2 - y1
        J22 = vertices[2, 3] - vertices[2, 1]  # y3 - y1
        J23 = vertices[2, 4] - vertices[2, 1]  # y4 - y1
        J31 = vertices[3, 2] - vertices[3, 1]  # z2 - z1
        J32 = vertices[3, 3] - vertices[3, 1]  # z3 - z1
        J33 = vertices[3, 4] - vertices[3, 1]  # z4 - z1

        # Mass matrix on element k
        Ck::Matrix{Float64} = zeros(10, 10)

        u_avg = mean(u[:, nds[1:4]], 2) # Average velocity over the element k (P1)

        # Loop over quadrature points
        for q in 1:length(weights)
            xi, eta, zeta = points[q, 1], points[q, 2], points[q, 3]
            
            # Transform to the reference element
            x = vertices[1, 1] + J11*xi + J12*eta + J13*zeta
            y = vertices[2, 1] + J21*xi + J22*eta + J23*zeta
            z = vertices[3, 1] + J31*xi + J32*eta + J33*zeta

            # Evaluate on the current quadrature point the
                #  2nd order Lagrange shape function
                #  The gradient of the 2nd order Lagrange shape function
            
            for i in 1:10 # All nodes of the element

                # Basis function on the quadrature point
                phi[i] =   S[1, i, k] + S[2, i, k]*x + S[3, i, k]*y + S[4, i, k]*z 
                         + S[5, i, k]*x^2 + S[6, i, k]*x*y + S[7, i, k]*x*z
                         + S[8, i, k]*y^2 + S[9, i, k]*y*z 
                         + S[10, i, k]*z^2
                
                # Gradient of basis function on quadrature point
                gradPhi[1, i] = S[2, i, k] + 2*S[5, i, k] *x + S[6, i, k]*y + S[7, i, k]*z
                gradPhi[2, i] = S[3, i, k] + 2*S[8, i, k] *y + S[6, i, k]*x + S[9, i, k]*z
                gradPhi[3, i] = S[4, i, k] + 2*S[10, i, k]*z + S[7, i, k]*x + S[9, i, k]*y
            
            end # Loop over each node of the element
            
            # Accumulate to local matrix
            w = weights[q] * mesh.VE[k] # detJ/6
            for j in 1:10
                grad_j = dot(u_avg, gradPhi[:, j])
                for i in 1:10
                    Ck[i, j] += w * grad_j * phi[i] * F[k]
                end
            end

        end # Loop over quadrature points

        Clocal[:, k] = Ck[:]
    end # Loop over the mesh elements

    # Assmble the sparse global matrix
    C = spzeros(mesh.nv, mesh.nv)
    n = 0
    for i in 1:10
        for j in 1:10
            n += 1
            C += sparse(mesh.t[i,:], mesh.t[j,:], Clocal[n,:]
                        , mesh.nv, mesh.nv)
        end
    end

    return C
end



# 3D Tetrahedron Gaussian Quadrature
function GaussQuadrature3D(precision::Integer)
    # Returns quadrature points and weights for reference tetrahedron
    # Reference tetrahedron vertices: (0,0,0), (1,0,0), (0,1,0), (0,0,1)
    #   https://www.cfd-online.com/Wiki/Code:_Quadrature_on_Tetrahedra

    # The weights all sum to 1/6

    if precision == 1

        points = [ 
        0.5854101966249685  0.1381966011250105 0.1381966011250105;
        0.1381966011250105  0.1381966011250105 0.1381966011250105;
        0.1381966011250105  0.1381966011250105 0.5854101966249685;
        0.1381966011250105  0.5854101966249685 0.1381966011250105 
        ]
        
        weights = [0.25 0.25 0.25 0.25]./6.0
        
    elseif precision == 2
        points = [ 
        0.2500000000000000  0.2500000000000000  0.2500000000000000; 
        0.5000000000000000  0.1666666666666667  0.1666666666666667; 
        0.1666666666666667  0.1666666666666667  0.1666666666666667; 
        0.1666666666666667  0.1666666666666667  0.5000000000000000; 
        0.1666666666666667  0.5000000000000000  0.1666666666666667
        ]
        
        weights = [-0.8 0.45 0.45 0.45 0.45]./6.0;
        
    elseif precision == 3
        
        points = [ 
                0.2500000000000000  0.2500000000000000  0.2500000000000000;
                0.7857142857142857  0.0714285714285714  0.0714285714285714; 
                0.0714285714285714  0.0714285714285714  0.0714285714285714; 
                0.0714285714285714  0.0714285714285714  0.7857142857142857; 
                0.0714285714285714  0.7857142857142857  0.0714285714285714; 
                0.1005964238332008  0.3994035761667992  0.3994035761667992; 
                0.3994035761667992  0.1005964238332008  0.3994035761667992; 
                0.3994035761667992  0.3994035761667992  0.1005964238332008; 
                0.3994035761667992  0.1005964238332008  0.1005964238332008; 
                0.1005964238332008  0.3994035761667992  0.1005964238332008; 
                0.1005964238332008  0.1005964238332008  0.3994035761667992
              ]

        weights = [ -0.0789333333333333
                    0.0457333333333333
                    0.0457333333333333
                    0.0457333333333333
                    0.0457333333333333
                    0.1493333333333333
                    0.1493333333333333
                    0.1493333333333333
                    0.1493333333333333
                    0.1493333333333333
                    0.1493333333333333]./6.0

    elseif precision == 4

        points = [
            0.2500000000000000 0.2500000000000000 0.2500000000000000;
            0.0000000000000000 0.3333333333333333 0.3333333333333333;
            0.3333333333333333 0.3333333333333333 0.3333333333333333;
            0.3333333333333333 0.3333333333333333 0.0000000000000000;
            0.3333333333333333 0.0000000000000000 0.3333333333333333;
            0.7272727272727273 0.0909090909090909 0.0909090909090909;
            0.0909090909090909 0.0909090909090909 0.0909090909090909;
            0.0909090909090909 0.0909090909090909 0.7272727272727273;
            0.0909090909090909 0.7272727272727273 0.0909090909090909;
            0.4334498464263357 0.0665501535736643 0.0665501535736643;
            0.0665501535736643 0.4334498464263357 0.0665501535736643;
            0.0665501535736643 0.0665501535736643 0.4334498464263357;
            0.0665501535736643 0.4334498464263357 0.4334498464263357;
            0.4334498464263357 0.0665501535736643 0.4334498464263357;
            0.4334498464263357 0.4334498464263357 0.0665501535736643
        ]
        

        weights = [0.1817020685825351 
                   0.0361607142857143 
                   0.0361607142857143 
                   0.0361607142857143
                   0.0361607142857143
                   0.0698714945161738
                   0.0698714945161738
                   0.0698714945161738
                   0.0698714945161738
                   0.0656948493683187
                   0.0656948493683187
                   0.0656948493683187
                   0.0656948493683187
                   0.0656948493683187
                   0.0656948493683187]./6.0


        
    else
        @error "Requested precision for 3D tetrahedron Gaussian quadrature is not available. Limit is 4"
        return nothing
    end
    
    return weights, points
end