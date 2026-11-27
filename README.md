# Landau-Lifshitz-Bernoulli (LLBe)
This repository holds a minimal code example of how to run a micromagnetic simulation following the LLBe equation, with the hybrid Finite-Element/Boundary-Element method.

## Instructions
- Open the julia Repl
- Press ']' key to switch to the package manager "pkg >"
- Run `add Gmsh LinearAlgebra SparseArrays StaticArrays IterativeSolvers Dierckx DelimitedFiles`
- Clone this repo
- Open a terminal, move to the repo directory and run `julia main.jl`

After the execution is concluded, the user will have a `fig.png` with the hysteresis loop.

## Femeko.jl
This minimal code example relies on my comprehensive Finite-Element repository [Femeko.jl](https://codeberg.org/rkiefe/femeko.jl), which we include its `src/` here for convenience.
