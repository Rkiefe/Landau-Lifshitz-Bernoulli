# Universal constants
const mu0::Float64 = pi*4e-7 # [N/A2] vacuum magnetic permeability
const muB::Float64 = 9.274e-24 # [J/T] Bohr magneton
const kB::Float64 = 1.380649e-23 # [J/K] Boltzmann constant
const avogadro::Float64 = 6.02214076e23 # Particles per mol

using Dierckx

include("src/Femeko.jl")
include("src/BEM.jl")
include("LLBe.jl")

print("Loading GLMakie... "); using GLMakie; println("Done.")

function load_dataset()
	M = vec(readdlm("data/M.txt"))
	H = vec(readdlm("data/H.txt"))
	spl = Spline1D(H, M; k=1, bc="nearest")
	return spl
end

function (@main)(args)

	# Equilibrium magnetization
	Meq = load_dataset()

	# Simulation settings
	nSteps = 2_000 		# Maximum number of time steps
	maxTorque = 1e-6 	# Stop criteria
	verbose = false 	# Output each iteration log info
	alpha_long = 0.01 	# Longitudinal damping

	# Setup material properties
	Kan = 4.9e6  			# [J/m3] Anisotropy energy at 0 K
	uan = [0.0, 0.0, 1.0] 	# Easy-axis direction
	Ms = 1.61 		# [T]

	# Scale the anisotropy constant
	Kan *= (Meq(0.0)/Ms)^10.0
	println("Kan = ", Kan)

	# Create 3D model
	gmsh.initialize()
	addCuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
	mesh = Mesh([], 1.25) # Create mesh
	gmsh.finalize()

	# Create the micromagnetics data struct
	llbe = LLBe(mesh; Kan = Kan, uan = uan, bloch = alpha_long)

	# Initial conditions
	Ha = [0.0, 0.0, 0.0] # [T] Applied field
	M = zeros(Float64, 3, mesh.nv)
	M[3, :] .= 0.05*Ms

	# Hysteresis loop
	fig = Figure(fontsize=20)
	ax = Axis(fig[1,1])

	direction = 3
	maxH = 1.0

	Hspan = range(maxH, -maxH, 41)
	Hspan = vcat(Hspan, Hspan[end:-1:1])

	M_H = zeros(Float64, length(Hspan))
	for (i, h) in enumerate(Hspan)
		println("$i/", length(Hspan), " | H = ", h)

		Ha .= 0.0
		Ha[direction] = h

		# Applied field [T]
		llbe.Ha[1, :] .= Ha[1]
		llbe.Ha[2, :] .= Ha[2]
		llbe.Ha[3, :] .= Ha[3]

		runLLBe!(llbe, mesh, M, Meq, Ms
				; saveDynamics=true, verbose=verbose, nSteps=nSteps, maxTorque=maxTorque)

		# Average M
		M_avg = [0.0, 0.0, 0.0]
		for i in 1:mesh.nv
			M_avg += M[:, i]
		end
		M_avg[:] ./= mesh.nv
		println("LLBe <M> : ", M_avg)

		M_H[i] = M_avg[direction]
	end

	lines!(ax, Hspan, M_H)
	scatter!(ax, Hspan, M_H)
	ax.xlabel = "Applied field (T)"
	ax.ylabel = "<Mz> (T)"
	
	save("fig.png", fig)
	# wait(display(fig))
	
	return 0
end