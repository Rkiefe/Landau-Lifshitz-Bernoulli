#=
        Femeko mesh data structure
    
    This file holds the logic to automatically create a mesh with Gmsh with local 
    refinement on target cells and with 1st or 2nd order elements for 2D and 3D
=#

# Holds the mesh information needed for FEM simulations
struct MESH

    order::Int32 # 1 - Linear, 2 - Quadratic
    nv::Int32 # Number of nodes
    nt::Int32 # Number of elements
    ns::Int32 # Number of surface elements
    ne::Int32 # Number of mid-points
    
    n_cell_elements::Int32  # Number of elements in 'cells'
    n_cell_nodes::Int32     # Numberf of nodes in 'cells'

    p::Matrix{Float64}            # Node coordinates, 3 by nv
    t::Matrix{Int32}              # Connectivity list, 4 or 10 by nt
    surfaceT::Matrix{Int32}       # Every surface element, 4 or 7 by ns. 3 or 6 nodes + surface ID
    edges::Vector{Int32}          # Gmsh label of each edge midpoint (2nd order mesh node)
    local_edge_map::Vector{Int32} # Map gmsh mid-points labels to a 1:ne array (empty @ order < 2)
    elementID::Vector{Int32}      # Map mesh volume elements to the parent Cell/Volume ID

    
    cell_elements::Vector{Int32} # Elements in 'cells' optional input @ Mesh()
    cell_nodes::Vector{Int32}    # Nodes in 'cells' ...
    
    VE::Vector{Float64} # Volume of each mesh element
    AE::Vector{Float64} # Area of every surface mesh element
                        # OR area of each triangle of a 2D mesh

    normal::Matrix{Float64} # Normal of each surface triangle

    element_quality::Vector{Float64} # Quality of each individual element (metric="minSICN")

end

function mesh_info(mesh::MESH)
    println("Elements: ", mesh.nt)
    println("Nodes: ", mesh.nv)
    println("Boundary elements: ", mesh.ns)
    println("Minimum element quality: ", minimum(mesh.element_quality) )
    println("Average element quality: ", sum(mesh.element_quality)/mesh.nt )
    println("Maximum element quality: ", maximum(mesh.element_quality) )
    println("Order: ", mesh.order)

    if mesh.n_cell_elements > 0
        println("Elements in 'cells': ", mesh.n_cell_elements)
        println("Nodes in 'cells': ", mesh.n_cell_nodes)
    end

    if mesh.order > 1
        println("Mid-points: ", mesh.ne)
    end
    return nothing
end

# Save individual properties of 'mesh' to .txt
function saveMesh(mesh::MESH, folder="/")
    save2file(folder*"node_connectivity.txt", mesh.t)
    save2file(folder*"node_coordinates.txt", mesh.p)
    save2file(folder*"surface_triangle_connectivity.txt", mesh.surfaceT)
    save2file(folder*"cell_nodes.txt", mesh.cell_nodes)
    save2file(folder*"cell_elements.txt", mesh.cell_elements)
    save2file(folder*"element_volume.txt", mesh.VE)
    save2file(folder*"element_area.txt", mesh.AE)        # (3D) Outer surface, (2D) All elements
    save2file(folder*"surface_normals.txt", mesh.normal) # (3D) Outer surface, (2D) Outer line
    save2file(folder*"quality.txt", mesh.element_quality) # Quality of each element ('t')
end

# Wrapper for model/mesh/getElementsByType()
function get_elements(dim::Integer, order::Integer)
#= GMSH documentation for element type (page 357)
    1  ..... 2-node line.
    2  ..... 3-node triangle.
    4  ..... 4-node tetrahedron.
    8  ..... 3-node second order line (2 nodes associated with the vertices and 1 with the edge).
    9  ..... 6-node second order triangle (3 vertices and 3 edges).
    11 ..... 10-node second order tetrahedron (4 vertices and 6 edges).
=#
    if dim == 3
        if order == 1
            tags, t = gmsh.model.mesh.getElementsByType(4)  # Tetrahedron
            t = reshape(t, 4, Int(length(t)/4))
            return tags, t

        else # order = 2
            tags, t = gmsh.model.mesh.getElementsByType(11)  # Tetrahedron
            t = reshape(t, 10, Int(length(t)/10))
            return tags, t
        end

    elseif dim == 2
        if order == 1
            tags, t = gmsh.model.mesh.getElementsByType(2) # triangle
            t = reshape(t, 3, Int(length(t)/3))
            return tags, t

        else # order = 2
            tags, t = gmsh.model.mesh.getElementsByType(9) # triangle
            t = reshape(t, 6, Int(length(t)/6))
            return tags, t
        end

    elseif dim == 1
        if order == 1
            tags, t = gmsh.model.mesh.getElementsByType(1) # 2 node line
            t = reshape(t, 2, Int(length(t)/2))
            return tags, t

        else # order = 2
            tags, t = gmsh.model.mesh.getElementsByType(8) # 3 node second order line (2 vertices, 1 midpoint)
            t = reshape(t, 3, Int(length(t)/3))
            return tags, t
        end
    end
end

# Generate a 2D or 3D mesh, depending on the entities present
function Mesh(cells=Tuple{Int32,Int32}[], # [(dim, id)] targets for local refinement
              global_size=0.0, # Global mesh element size target
              refine_size=0.0, # Local refinement element size target
              order=1;         # 1st or 2nd order mesh. Default 1
              save_mesh::Bool=false) # Save mesh parameters to text
    
    # NOTE: you can use extendLocalRefinement(0) before Mesh() 
    # to keep the local refinement near the boundaries of 'cells'

    # Set target mesh order
    if order > 1
        gmsh.option.setNumber("Mesh.ElementOrder", 2)       # Set to quadratic
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)  # Dont conform at the boundary (keeps elements regular)
    end
    
    # Set Global mesh element size target
    global_size > 0 ? gmsh.option.setNumber("Mesh.MeshSizeMax", global_size) : nothing

    # Set local refinement on each cell in 'cells'
    if refine_size > 0 && !isempty(cells)
        refineCell(cells, refine_size, global_size)
    end

    # Get all dim=3 entities
    volumes = gmsh.model.getEntities(3) # Vector{Tuple{Int32, Int32}}
    model_dim = isempty(volumes) ? 2 : 3 # if empty, expect a 2D model

    # Get all entitie IDs in 'cells'
    cell_id = zeros(Int32, length(cells))
    for i in 1:length(cells)
        cell_id[i] = cells[i][2] # (dim, tag)[2]
    end

    # Generate mesh
    gmsh.model.mesh.generate(model_dim)

    # -- Optimize the mesh --
    # "Gmsh"(default)
    # Other options: "NetGen", "HighOrder", "Relocate3D", "HighOrderElastic", "UntangleMeshGeometry"
    order < 2 ? gmsh.model.mesh.optimize() : gmsh.model.mesh.optimize("HighOrder")
    
    # Get node coordinates
    _, p, _ = gmsh.model.mesh.getNodes() # Node tags, node coords., parametric coords.
    p = reshape(p, 3, Int(size(p,1)/3))  # 3 by 'nv' matrix of Float64 
    nv = size(p, 2)                      # Number of nodes

    # Get element tags
    t_tags, t = get_elements(model_dim, order)
    nt = size(t, 2)

    # Get the quality of each element 't'
    element_quality = gmsh.model.mesh.getElementQualities(t_tags)

    # Set a cell ID to each mesh element
    elementID = zeros(Int32, nt)
    for k in 1:nt
        # Cell ID of this element
        _, _, _, id = gmsh.model.mesh.getElement(t_tags[k]) # element type , nodes of the element , dimension , id
        elementID[k] = id
    end

    # Get the surface triangle elements
    surfaceT_tags, surfaceT = get_elements(model_dim-1, order)    
    ns = size(surfaceT, 2) # Number of surface elements

    # Add row to 'surfaceT' to include boundary id
    surfaceT = vcat(surfaceT, zeros(Int32, 1, ns))
    for i in 1:ns
        # Get ID of the element of the current surface triangle
        _,_,_, id = gmsh.model.mesh.getElement(surfaceT_tags[i])
        surfaceT[end, i] = id
    end

    # Mesh edges (mid-points in a 2nd order mesh)
    edges = Int32[] # Stays empty if order < 2
    if order > 1 
        if model_dim == 3
            edges = unique(t[5:10, :]) # 10 node tetrahedron
        else
            edges = unique(t[4:6, :])  # 6 node triangle
        end
    end
    ne = length(edges)

    # Gmsh does start the 2nd-order mesh nodes after the 1st-order nodes.
    # Map the edge labels to a 1:ne array
    local_edge_map = ne > 1 ? zeros(Int32, maximum(edges)) : Int32[]
    for e in 1:ne
        edge = edges[e]          # Original gmsh label (it's unique)
        local_edge_map[edge] = e # Map gmsh label to ordered label
    end

    # Store the element labels that are inside 'cells'
    cell_elements = length(cells) > 0 ? zeros(Int32, nt) : Int32[] # At most, every element is in 'cells'
    n_cell_elements = 0 # Prepare the count of elements
    for k in 1:nt
        _, _, _, id = gmsh.model.mesh.getElement(t_tags[k]) # element type , nodes of the element , dimension , id
        
        if id in cell_id
            n_cell_elements += 1
            cell_elements[n_cell_elements] = k
        end
    end
    cell_elements = cell_elements[1:n_cell_elements] # Remove non-zeros

    # Store the node labels that are inside 'cells'
    cell_nodes = unique(t[:, cell_elements])
    n_cell_nodes = length(cell_nodes)

    # Element volumes
    VE = zeros(Float64, nt)
    for k in 1:nt
        VE[k] = model_dim > 2 ? elementVolume(p, t[1:4, k]) : areaTriangle(p[1, t[1:3, k]], p[2, t[1:3, k]], p[3, t[1:3, k]])
    end

    # List of all surface triangle normals
    normal = zeros(Float64, model_dim, ns)
    AE     = zeros(Float64, ns)
    for i in 1:ns
        nds = model_dim > 2 ? surfaceT[1:3, i] : surfaceT[1:2, i]
        normal[:, i] .= model_dim > 2 ? normalSurface(p, nds) : normalEdge(p, nds)
        AE[i] = model_dim > 2 ? areaTriangle(p[1, nds], p[2, nds], p[3, nds]) : norm(p[1:2, nds[2]] - p[1:2, nds[1]])
    end

    mesh = MESH(order, nv, nt, ns, ne, n_cell_elements, n_cell_nodes,
                p, t, surfaceT, edges, local_edge_map, elementID,
                cell_elements, cell_nodes,
                VE, AE, normal,
                element_quality)

    mesh_info(mesh)

    # Save mesh to .txt
    save_mesh ? saveMesh(mesh) : nothing

    return mesh
end

# Sort the quadratic mesh vertices and edge midpoints
function sortMeshNodes2D(mesh::MESH)
    # Vertices must start from 1 to 'nVertices'. Edge midpoints  must 
    # start from 'nVertices'+1 to mesh.nv

    vertices::Vector{Int32} = unique(vec(mesh.t[1:3,:]))
    nVertices::Int32 = length(vertices)

    edgeMidPoints::Vector{Int32} = unique(vec(mesh.t[4:6,:]))
    nEdges::Int32 = length(edgeMidPoints)
    
    # Map the mesh nodes to the ordered array of nodes + edge midpoints
    vertexID::Vector{Int32} = zeros(mesh.nv)
    for i in 1:nVertices
        vertexID[vertices[i]] = i
    end

    # Map the edge midpoints to the ordered array of nodes + edge midpoints
    for i in 1:nEdges
        vertexID[edgeMidPoints[i]] = nVertices + i
    end

    return vertexID, nVertices
end # Sort 2D quadratic mesh

# Get the normal vector to the boundary edge
function normalEdge(p, nds)
    p1 = p[:, nds[1]]
    p2 = p[:, nds[2]]
    v = p2-p1
    n = [-v[2], v[1]] # Normal to edge

    return n./norm(n)
end

# Normal to surface triangle
function normalSurface(p, nds)
    # Reshape coords into 3 points (x,y,z)
    p1 = p[:,nds[1]]
    p2 = p[:,nds[2]]
    p3 = p[:,nds[3]]
    # Edge vectors
    v1 = p2 - p1
    v2 = p3 - p1
    # Cross product (normal vector)
    n = [v1[2]*v2[3] - v1[3]*v2[2],
         v1[3]*v2[1] - v1[1]*v2[3],
         v1[1]*v2[2] - v1[2]*v2[1]]

    return n ./ sqrt(n[1]^2 + n[2]^2 + n[3]^2)
end # Normal to surface triangle

# Sets a volume element to each surface element
function surface2volume(mesh::MESH)
    surface2element::Vector{Int32} = zeros(mesh.ns)

    for s in 1:mesh.ns
        surface_nds = @view mesh.surfaceT[1:3, s]

        for k in 1:mesh.nt
            nds = @view mesh.t[1:4, k]
            overlap = intersect(nds, surface_nds)

            if length(overlap) > 2 # Found the surface element
                surface2element[s] = k
                break
            end
        end
    end

    return surface2element
end

# Area of the 3D triangle
function areaTriangle(xt::AbstractVector{Float64},
                      yt::AbstractVector{Float64},
                      zt::AbstractVector{Float64})

    Atr::Float64 = 0.5*sqrt(det([xt';yt';[1 1 1]])^2 + det([yt';zt';[1 1 1]])^2 + det([zt';xt';[1 1 1]])^2)

    return Atr
end # Area of the 3D triangle

# Mesh element volume
function elementVolume(p,nds)
    # Extract the four nodes (columns of p)
    A = p[:, nds[1]]
    B = p[:, nds[2]]
    C = p[:, nds[3]]
    D = p[:, nds[4]]

    # Compute vectors AB, AC, AD
    AB = B - A
    AC = C - A
    AD = D - A

    # Compute the scalar triple product (AB ⋅ (AC × AD))
    cross_AC_AD = [AC[2]*AD[3] - AC[3]*AD[2],
                   AC[3]*AD[1] - AC[1]*AD[3],
                   AC[1]*AD[2] - AC[2]*AD[1]]
    triple_product = AB[1] * cross_AC_AD[1] + AB[2] * cross_AC_AD[2] + AB[3] * cross_AC_AD[3]

    # Volume = (1/6) * |triple_product|
    volume = abs(triple_product) / 6.0
    return volume
end # Mesh element volume

# Set mesh extension to on/off (default off)
function extendLocalRefinement(value = 0)
    # 0 -> Dont extend mesh size, to prevent over-refinement inside entity
    # 1 -> Extend mesh refinement
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", value)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", value)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", value)
end

# Local mesh refinement on target cell
function refineCell(cell,localSize,meshSize)
    # Sets every volume in 'cell' to be locally refined with target 'localSize' 

    # Get the boundary of the cell 
    cell_boundary = gmsh.model.getBoundary(cell, false, false, false)

    # Create a distance field for local refinement
    distance_field = gmsh.model.mesh.field.add("Distance")

    if cell_boundary[1][1] < 2 # 1 -> curves
        gmsh.model.mesh.field.setNumbers(distance_field, "CurvesList", [s[2] for s in cell_boundary])
    else # 2 -> faces
        gmsh.model.mesh.field.setNumbers(distance_field, "FacesList", [s[2] for s in cell_boundary])
    end

    # Set number of sampling points over the surfaces
    gmsh.model.mesh.field.setNumber(distance_field, "Sampling", 500) # default is 100

    # Enforce the distance field by a threshold field
    setDistanceField(distance_field, meshSize, localSize, 2*meshSize)

end # Local mesh refinement on target cell

function setDistanceField(distance_field, meshSize, localSize, refineRange)

    # Create a threshold field that defines the refinement region
    threshold_field = gmsh.model.mesh.field.add("Threshold")

    gmsh.model.mesh.field.setNumber(threshold_field, "InField", distance_field)
    gmsh.model.mesh.field.setNumber(threshold_field, "SizeMin", localSize)
    gmsh.model.mesh.field.setNumber(threshold_field, "SizeMax", meshSize)
    gmsh.model.mesh.field.setNumber(threshold_field, "DistMin", localSize)
    gmsh.model.mesh.field.setNumber(threshold_field, "DistMax", refineRange)

    # gmsh.model.mesh.field.setNumber(threshold_field, "Sigmoid", true)
    gmsh.model.mesh.field.setAsBackgroundMesh(threshold_field)
end

function findNodes(mesh::MESH, region::String, id)
    # region    - face | volume
    # id        - Int or vector of Int 

    nodesFound::Vector{Int32} = zeros(mesh.nv)
    n::Int32 = 0 # Number of nodes found
    
    if region == "face" || region == "Face" # added "Face" to handle variations

        # Go to each surface triangle
        for s in 1:mesh.ns
            # Get the surface id of current triangle
            current_Id::Int32 = mesh.surfaceT[end,s]
            if current_Id in id
                # Nodes of current triangle
                nds = @view mesh.surfaceT[1:3,s]

                # Update number of nodes found
                for nd in nds
                    if nodesFound[nd] < 1   # Only count those who were not found yet
                        n += 1                  # count it
                    end
                end

                # Update the nodes found with desired face ID
                nodesFound[nds] .= 1
            end
        end

        # Prepare the output
        nodes::Vector{Int32} = zeros(n)
        j::Int32 = 0
        for nd in 1:mesh.nv
            if nodesFound[nd] > 0
                j += 1
                nodes[j] = nd
            end
        end

    else # volume
        # not implemented yet
    end

    return nodes
end

# Get the global nodes of a local edge index 'ie'
# of a global element index 'k'
function NodesFromLocalEdge( mesh::MESH, 
                             k, # Global element index
                             ie # Local edge index (1 to 6)
                            )
# Follows the schematics from the GMSH reference manual

    # Triangle nodes
    nds = @view mesh.t[1:4, k]

    if ie == 1 || ie == 2
        i = ie
        j = ie+1
    
    elseif ie == 3 || ie == 4
        i = ie
        j = 1
    
    elseif ie == 5
        i = 3
        j = 4
    
    elseif ie == 6
        i = 2
        j = 4
    end
    
    # The edge nodes must be sorted
    if nds[i] > nds[j]
        aux = i
        i = j
        j = aux
    end

    return i, j
end

# Find the element (triangle) that contains the node (xq, yq, 0.0)
function findElement2D(mesh::MESH, xq::Float64, yq::Float64)
    # Check what triangle has the point P inside it. Algorithm from
    # https://blackpawn.com/texts/pointinpoly/#:~:text=//%20Compute%20vectors%20v0%20=%20C%20%2D,0)%20&&%20(u%20+%20v%20%3C%201)
    
    tag::Int32 = 0 # Tag of the element that contains P

    for k in 1:mesh.nt
        nds = @view mesh.t[:, k]

        AC = mesh.p[:, nds[3]] - mesh.p[:, nds[1]]
        AB = mesh.p[:, nds[2]] - mesh.p[:, nds[1]]
        AP = [xq, yq, 0.0] - mesh.p[:, nds[1]]

        ACAC = dot(AC, AC) # 00
        ACAB = dot(AC, AB) # 01
        ACAP = dot(AC, AP) # 02
        ABAB = dot(AB, AB) # 11
        ABAP = dot(AB, AP) # 12

        # Barycentric coordinates
        invDenom = 1.0 / (ACAC*ABAB - ACAB*ACAB)
        u = (ABAB*ACAP - ACAB*ABAP) * invDenom
        v = (ACAC*ABAP - ACAB*ACAP) * invDenom

        # Check if P is inside
        if u >= 0 && v >= 0 && (u + v < 1) # Its inside
            tag = k
            break
        end # Check if P is inside

    end # Search each mesh element (triangle)

    return tag
end # Find the element that contains the coordinate P inside it

# Interpolation over a scattered mesh of nodes
function interp2Dmesh(mesh::MESH, xq::Float64, yq::Float64, T::Vector{Float64})

    # Find the mesh element closest/containing the target node
    tag = findElement2D(mesh, xq, yq)

    nds = @view mesh.t[1:3, tag]
    P1 = mesh.p[:, nds[1]]
    P2 = mesh.p[:, nds[2]]
    P3 = mesh.p[:, nds[3]]

    # Set the Z value to the input values
    if length(T) == mesh.nt # T is expected to be defined over the elements of the mesh
        P1[3] = T[tag]
        P2[3] = T[tag]
        P3[3] = T[tag]
    
    else  # T is defined over the nodes of the mesh
        P1[3] = T[nds[1]]
        P2[3] = T[nds[2]]
        P3[3] = T[nds[3]]
    end

    # Create a plane for interpolation
    AB = P2-P1
    AC = P3-P1
    n = cross(AB, AC)
    a, b, c = n
    d = -dot(n, P1)

    # Get the interpolation of the solution on the mesh element
    zq = -(a*xq + b*yq + d)/c

    return zq
end # Interpolate value over the mesh

# Find the element (triangle) that contains the node (xq, yq, 0.0)
function findElement3D(mesh::MESH, xq::Float64, yq::Float64, zq::Float64)
    # Check what tetrahedron has the point P inside it. Algorithm extended from 2D to 3D, based on
    # https://blackpawn.com/texts/pointinpoly/#:~:text=//%20Compute%20vectors%20v0%20=%20C%20%2D,0)%20&&%20(u%20+%20v%20%3C%201)
    
    tag::Int32 = 0 # Tag of the element that contains P

    for k in 1:mesh.nt
        nds = @view mesh.t[:, k] # Nodes of the tetrahedron

        A = mesh.p[:, nds[1]]
        B = mesh.p[:, nds[2]]
        C = mesh.p[:, nds[3]]
        D = mesh.p[:, nds[4]]

        AB = B - A
        AC = C - A
        AD = D - A
        AP = [xq, yq, zq] - A

        M = [AB AC AD] # 3x3 matrix
        detM = dot(AB, cross(AC, AD))

        if abs(detM) < 1e-12 # Degenerate tetrahedron
            @warn "findElement3D(), skipping degenerate tetrahedron"
            continue
        end

        invDet = 1.0 / detM

        # Barycentric coordinates
        v = dot(cross(AC, AD), AP) * invDet
        u = dot(cross(AP, AD), AB) * invDet  # Note: cross(AB, AP) would give negative
        w = dot(cross(AB, AC), AP) * invDet

        # Check if point is inside tetrahedron
        # All barycentric coordinates should be >= 0 and sum <= 1
        if v >= 0 && u >= 0 && w >= 0 && (v + u + w) <= 1 # Its inside
           tag = k
           break
        end # Check if P is inside

    end # Search each mesh element (triangle)

    return tag
end # Find the element that contains the coordinate P inside it

# Interpolation over a scattered mesh of nodes
function interp3Dmesh(mesh::MESH
                    , xq::Float64, yq::Float64, zq::Float64 # Input coordinate query
                    , T::Vector{Float64} # Value of the result over the mesh  
                     )
# Note: T can be on either the nodes or the elements
# Note on performance: This interpolation method 
# is about 1000x faster than calculating the linear basis function of each node

    # Find the mesh element closest/containing the target node
    tag = findElement3D(mesh, xq, yq, zq)

    nds = @view mesh.t[1:4, tag]
    P1 = [mesh.p[:, nds[1]]; 0.0] # x,y,z, W
    P2 = [mesh.p[:, nds[2]]; 0.0] # ...
    P3 = [mesh.p[:, nds[3]]; 0.0]
    P4 = [mesh.p[:, nds[4]]; 0.0]

    # Set the W value to the result
    if length(T) == mesh.nt # T is expected to be defined over the elements of the mesh
        P1[4] = T[tag]
        P2[4] = T[tag]
        P3[4] = T[tag]
        P4[4] = T[tag]

    else  # T is defined over the nodes of the mesh
        P1[4] = T[nds[1]]
        P2[4] = T[nds[2]]
        P3[4] = T[nds[3]]
        P4[4] = T[nds[4]]

    end

    # Create a plane for interpolation
    AB = P2-P1
    AC = P3-P1
    AD = P4-P1

    M = [[P1 P2 P3 P4]' ones(4)] # 4 by 5 matrix, underdetermined

    # Solution is 1D nullspace of M
    NS = nullspace(M)
    if size(NS, 2) < 1
        @error "interp3Dmesh() , No nontrivial solution found for the hyperplane interpolation"
    end

    # Take the first basis vector as the normal to the hyperplane
    n = NS[:, 1]  # ax + by + cz + dw + e = 0 <-> dot(n, [x,y,z,w]) + e = 0
    n ./= norm(n)

    # Get the interpolation of the solution on the mesh element
    w = -(n[1]*xq + n[2]*yq + n[3]*zq + n[5])/n[4]
    return w

end # Interpolate value over the mesh

# View the mesh using Makie
function viewMesh(mesh::MESH)
    fig = Figure()
    ax = Axis3(fig[1, 1], aspect=:data, title="")
    
    # Convert surface triangles to Makie format
    faces = [GLMakie.GLTriangleFace(mesh.surfaceT[1,i], 
                                    mesh.surfaceT[2,i], 
                                    mesh.surfaceT[3,i]) for i in 1:size(mesh.surfaceT,2)]
    
    # Create mesh plot using surface triangles
    mesh!(ax, mesh.p', faces,
            color=:lightblue,
            transparency=true,
            alpha=0.3)

    wait(display(fig))
end # View the mesh using Makie