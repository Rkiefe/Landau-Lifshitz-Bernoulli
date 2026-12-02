# Landau-Lifshitz-Bernoulli (LLBe)
This repository holds a minimal code example of how to run a micromagnetic simulation following the LLBe equation, with the hybrid Finite-Element/Boundary-Element method.

## Instructions

### Requirements
This implementation was pre-compiled for Ubuntu 24.04.
External packages:
- GMSH
- Eigen

### GMSH
Download the gmsh sdk
```
wget http://gmsh.info/bin/Linux/gmsh-4.15.0-Linux64-sdk.tgz
```
unzip
```
tar -xzf gmsh-4.15.0-Linux64-sdk.tgz
```
and gmsh is ready to use.

### Eigen

Update your clone of this repository to include Eigen
`git submodule update --init --recursive`

### Run
`make run`

### Output
The applied field sweep is stored in H.txt, and the projected average magnetization of the material is stored in M.txt.
