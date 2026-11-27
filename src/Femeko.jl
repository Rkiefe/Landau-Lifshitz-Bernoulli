# Kick-starts the simulation environment
println("Loading Femeko")

# Mandatory
using LinearAlgebra, SparseArrays, StaticArrays

# Recommended
using DelimitedFiles
# Used to
# . read material properties
# . read tesselations from Neper

# Model and mesh generation
include("geometry.jl")
include("mesh.jl")

# Finite Element Method functions
include("FEM.jl") 

println("Done loading Femeko")