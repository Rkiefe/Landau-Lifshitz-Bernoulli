#=
    Wrapper to Gmsh model occ kernel, simplifies model creation
=#

using Gmsh

# Add 2d rectangle from its center
function addRectangle(position, dimensions, cells=[])

    x = position[1] - dimensions[1]/2
    y = position[2] - dimensions[2]/2

    id = gmsh.model.occ.addRectangle(x, y, 0.0, 
                                    dimensions[1], dimensions[2])

    push!(cells,(2, id))

    # Sync kernel before exiting
    gmsh.model.occ.synchronize()
    
    return id
end

# Add 2d disk (circular)
function addDisk(position, radius, cells=[])
    id = gmsh.model.occ.addDisk(position[1],
                                position[2],
                                0.0,
                                radius,
                                radius)
    push!(cells,(2, id))
    
    # Sync kernel before exiting
    gmsh.model.occ.synchronize()
    
    return id
end

# Add a cuboid based on its center
function addCuboid(position, dimensions, cells=[])
    #=
        Makes a cuboid based on its centroid position
        Updates the cells list in case this cuboid is not meant to be
        the container of the simulation
    =#

    r = position - dimensions/2
    box = gmsh.model.occ.addBox(r[1], r[2], r[3], dimensions[1], dimensions[2], dimensions[3])
    
    append!(cells, [(3, box)])

    # Sync kernel before exiting
    gmsh.model.occ.synchronize()

    return box
end # Make a cuboid based on its center

# Add a sphere
function addSphere(position, radius, cells=[])
    #=
        Inputs:
            Position vector
            radius value
            cells <- a list of volumes (cells) that are inside a container
    =# 
    
    # Add a sphere to the current model
    sphere = gmsh.model.occ.addSphere(position[1],position[2],position[3],radius)

    # If sphere is not the container
    append!(cells, [(3, sphere)])

    # Sync kernel before exiting
    gmsh.model.occ.synchronize()
    
    return sphere
end # Make a sphere

function addCylinder(position, axis, radius, cells=[])
    # 'position' defines the center of the bottom base of the cylinder
    # 'axis' defines the direction of the cylinder (and length)

    id = gmsh.model.occ.addCylinder( position[1], 
                                     position[2], 
                                     position[3], 
                                     axis[1], 
                                     axis[2], 
                                     axis[3],
                                     radius)

    append!(cells, [(3, id)])

    # Sync kernel before exiting
    gmsh.model.occ.synchronize()

    return id
end # Make a cylinder

function addWedge(right_angle_pos=[0,0,0], # xyz coord of the right angle vertex
                  side_lengths=[1,1,1],    # Length of the wedge sides and height
                  ax_rotation=[0,0,0],     # Rotate wedge around this axis
                  angle=0                  # Angle of rotation
                  )

    # Create right-angle wedge
    id = gmsh.model.occ.addWedge(right_angle_pos[1], right_angle_pos[2], right_angle_pos[3], 
                                 side_lengths[1], side_lengths[2], side_lengths[3])

    # Rotate wedge
    if abs(angle) > 0.0
        gmsh.model.occ.rotate([(3, id)], 
                              right_angle_pos[1], right_angle_pos[2], right_angle_pos[3], 
                              ax_rotation[1], ax_rotation[2], ax_rotation[3], angle)
    end
    gmsh.model.occ.synchronize()

    return id
end

# Make a trapezoid with 4 right-angle wedges
function addTrapezoid(  P0::Vector{Float64},   # Left corner of the trapezoid
                        top::Float64,              # Length of the top
                        bottom::Float64,           # Length of the bottom
                        height::Float64,           # Height of the trapezoid
                        thickness::Float64,        # Thickness of the trapezoid
                        direction::Vector{Float64}; # Direction of the base of the trapezoid
                        merge=false # Fuse all wedges to a single volume
                      )
# XoY plane trapezoid

    if !(norm(direction) > 0.0)
        error("add_trapezoid(): |direction| must be larger than 0.0")
    end

    direction ./= norm(direction)    
    height_direction = cross([0.0, 0.0, 1.0], direction)
    base_angle = atan(direction[2]/direction[1])

    # P0 = [0, 0, 0]
    P1 = P0 + direction*0.5*(bottom-top) # Main vertex of the 1st right-angle wedge
    P2 = P1 + height_direction * height

    # 1st wedge
    id1 = addWedge(P1, [height, 0.5*(bottom-top), thickness], 
                 [0,0,1], pi/2 + base_angle)
    
    # 2nd wedge
    id2 = addWedge(P1, [top, height, thickness], 
                 [0,0,1], 0.0 + base_angle)
    
    # 3rd wedge
    P3 = P1+top*direction
    id3 = addWedge(P3, [0.5*(bottom-top), height, thickness], 
                 [0,0,1], 0.0 + base_angle)
    
    # 4th wedge
    P4 = P3 + height*height_direction
    id4 = addWedge(P4, [top, height, thickness], 
                 [0,0,1], pi + base_angle)

    out = [(3, id1), (3, id2), (3, id3), (3, id4)]

    # Merge all wedges to a single solid
    if merge
        out1, _ = gmsh.model.occ.fuse([(3, id1)], [(3, id2)])
        out2, _ = gmsh.model.occ.fuse([(3, id3)], [(3, id4)])
        out, _ = gmsh.model.occ.fuse(out1, out2)
        gmsh.model.occ.synchronize()
    end

    return out
end

# Create container based on current model surface (3D only)
function makeContainer(scale::Float64=5.0)

    # Get all surface entities
    surfaces = gmsh.model.getEntities(2)

    # Get all volume entities
    volumes = gmsh.model.getEntities(3)

    # Initialize min/max coordinates
    x_min = Inf
    y_min = Inf
    z_min = Inf
    x_max = -Inf
    y_max = -Inf
    z_max = -Inf

    # Find global bounding box of the STL
    for s in surfaces
        bb = gmsh.model.getBoundingBox(s[1], s[2])
        x_min = min(x_min, bb[1])
        y_min = min(y_min, bb[2])
        z_min = min(z_min, bb[3])
        x_max = max(x_max, bb[4])
        y_max = max(y_max, bb[5])
        z_max = max(z_max, bb[6])
    end

    Lx = x_max-x_min
    Ly = y_max-y_min
    Lz = z_max-z_min
    L = maximum([Lx,Ly,Lz])

    # Container position and dimensions
    center = [(x_min + x_max)/2, (y_min + y_max)/2, (z_min + z_max)/2]
    dimensions = scale*L

    if isempty(volumes) # Expect a 2D model
        box = addDisk(center, dimensions)
    else # Expect a 3D model
        box = addSphere(center, dimensions)
    end

    return box
end # Create container based on current model surface

# Import cad geometry file
function importCAD(file::String, cells, setContainer::Bool=false, scale::Float64=5.0)
    #= 
        Import cad geometry file and create a container
        if there is none
    =#

    # Import CAD file (BREP, STEP or IGES)
    gmsh.model.occ.importShapes(file)
    volume = gmsh.model.occ.healShapes()
    _,volume = volume[1]

    gmsh.model.occ.synchronize()
    cells = append!(cells,[(3,volume)])

    # Make a container for the stl file
    if setContainer
        box = makeContainer(scale)
        return box
    end

end # Import cad geometry file

# Boolean subtract the geometries
function occCut(cell1, cell2)

    outDimTags = gmsh.model.occ.cut(cell1, cell2)[1]
    gmsh.model.occ.synchronize()

    return outDimTags
end

function unifyModel()

    # Check model dimensions
    volumes = gmsh.model.getEntities(3)
    dim = isempty(volumes) ? 2 : 3

    cells = gmsh.model.getEntities(dim)
    nCells = length(cells)

    # Unify the model
    tags, tagsMap = gmsh.model.occ.fragment(cells, [])
    gmsh.model.occ.synchronize()

    # Get the new (dim, tag) vector of the unified model
    cells = gmsh.model.getEntities(dim)
    boundary = gmsh.model.getBoundary(cells)[1][2] # Tag of outer surface

    pop!(cells) # Remove the last cell

    if nCells != length(cells)
        @warn "fragment() modified the number of cell tags."
    end

    return boundary, cells
end

# Save variable to .txt
function save2file(fileName,input)
    # Saves matrix to a .txt file
    open(fileName, "w") do io
        for row in eachrow(input)
            println(io, join(row, " , "))  # Space-separated
        end
    end
end # Save matrix to .txt file

# Calculates the size of the variable and prints if verbose
function memory(var, verbose::Bool=true)
    mem::Float64 = Base.summarysize(var)/(1024*1024)
    
    if verbose
        println("Var size (MB): ", mem)
    end

    return mem
end

# Define a plane by two vectors ; a point of origin and a radius
function plane(pu, pv, origin = [0.0, 0.0, 0.0], radius::Float64 = 1.0, n::Integer = 10)

    # Define a range along the first direction
    span = range(-radius, radius, n)
    x1 = origin[1]/2 .+ span.*pu[1]
    y1 = origin[2]/2 .+ span.*pu[2]
    z1 = origin[3]/2 .+ span.*pu[3]
    
    # Same for the second direction
    x2 = origin[1]/2 .+ span.*pv[1]
    y2 = origin[2]/2 .+ span.*pv[2]
    z2 = origin[3]/2 .+ span.*pv[3]

    # Define the grid based on the range along the two directions
    X = zeros(n, n)
    Y = zeros(n, n)
    Z = zeros(n, n)
    for i in 1:n
        for j in 1:n
            # Any point in the plane is defined as linear combination of pu and pv
            X[i, j] = x1[i] + x2[j]
            Y[i, j] = y1[i] + y2[j]
            Z[i, j] = z1[i] + z2[j]
        end
    end

    return X, Y, Z
end