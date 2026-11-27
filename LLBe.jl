# Minimizes the energy of the micromagnetic model (LLBe)
# following Chen 1993

# Maximum angle rotation of any time-step
const maxStep::Float64 = min(1.0, 0.95*pi) # [rad]

# P1 basis function coefficients
struct LagrangeElements 
    a::Matrix{Float64}
    b::Matrix{Float64}
    c::Matrix{Float64}
    d::Matrix{Float64}
end

# LLBe datastruct
struct LLBe

    gilbert::Float64 # perpendicular damping
    bloch::Float64   # Longitudinal damping

    Kex::Float64         # [J/m]  Exchange energy constant
    Kan::Float64         # [J/m3] Anisotropy energy constant
    uan::Memory{Float64} # [|u| = 1] Easy-axis (fixed-size)


    Stiffness::Matrix{Float64}
    LHS # ::LU{Float64, Matrix{Float64}, Vector{Int64}}

    # Effective field contributions
    Ha::Matrix{Float64}  # [T] Applied field, 3 by n nodes
    Hd::Matrix{Float64}  # [T] Magnetostatic field, 3 by n nodes
    Hex::Matrix{Float64} # [T] Exchange field, 3 by n nodes
    Han::Matrix{Float64} # [T] Anisotropy field, 3 by n nodes
    Hef::Matrix{Float64} # [T] Effective field, 3 by n nodes

    # FEM basis function
    P1::LagrangeElements

    # Volume of each node (box method)
    Volumes::Memory{Float64}
    scale::Float64 # Scale of the model (nm = 1e-9)

    function LLBe(mesh::MESH; 
                  Kex::Float64=0.0, 
                  Kan::Float64=0.0, 
                  uan::Vector{Float64}=[0.0, 0.0, 0.0], 
                  scale::Float64=1e-9,
                  gilbert::Float64 = 1.0,
                  bloch::Float64 = 0.01)

        print("Computing FEM-BEM matrices... A ")
        A = denseStiffnessMatrix(mesh)

        print("B ")
        B = Bmatrix(mesh)

        print("C ")
        C = Cmatrix(mesh)
        
        println("D ")
        D = Dmatrix(mesh)
        
        print("Factorizing... ")
        LHS = [A -B; C D]
        LHSf = factorize(LHS)
        println("Done.")

        # Effective field contributions
        Ha = zeros(Float64, 3, mesh.nv)
        Hd = zeros(Float64, 3, mesh.nv)
        Hex = zeros(Float64, 3, mesh.nv)
        Han = zeros(Float64, 3, mesh.nv)
        Hef = zeros(Float64, 3, mesh.nv)

        # Volume of each node (box method)
        Volumes::Memory{Float64} = zeros(mesh.nv)
        for k in 1:mesh.nt
            nds = mesh.t[:, k]
            Volumes[nds] .+= mesh.VE[k]
        end

        # P1 coefficients (Linear basis function)
        print("Calculating the P1 element coefficients... ")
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

        # P1 struct
        P1 = LagrangeElements(P1a, P1b, P1c, P1d)
        println("Done.")

        new(gilbert, bloch, Kex, Kan, uan, A, LHSf, Ha, Hd, Hex, Han, Hef, P1, Volumes, scale)
    end
end

# Magnetostatic field with FEM/BEM
function magnetostaticField!(llbe::LLBe,
                             mesh::MESH, 
                             m::Matrix{Float64}) # Magnetization vector field

    # Load-vector
    RHS::Vector{Float64} = zeros(mesh.nv + mesh.ns)
    for k in 1:mesh.nt
        # nds = mesh.t[:, k]
        for i = 1:4          
            RHS[mesh.t[i, k]] += (m[1, mesh.t[i, k]] * llbe.P1.b[i,k] + 
                                  m[2, mesh.t[i, k]] * llbe.P1.c[i,k] + 
                                  m[3, mesh.t[i, k]] * llbe.P1.d[i,k] ) * mesh.VE[k]
        end
    end

    # Magnetic scalar potential
    u::Vector{Float64} = llbe.LHS\RHS

    # Demagnetizing field directly on the nodes
    llbe.Hd .= 0.0
    gradU = [0.0, 0.0, 0.0]
    for k in 1:mesh.nt

        gradU .= 0.0
        for i in 1:4
            gradU[1] += u[mesh.t[i, k]]*llbe.P1.b[i, k]
            gradU[2] += u[mesh.t[i, k]]*llbe.P1.c[i, k]
            gradU[3] += u[mesh.t[i, k]]*llbe.P1.d[i, k]
        end

        for i in 1:4
            llbe.Hd[1, mesh.t[i, k]] -= mesh.VE[k] * gradU[1]
            llbe.Hd[2, mesh.t[i, k]] -= mesh.VE[k] * gradU[2]
            llbe.Hd[3, mesh.t[i, k]] -= mesh.VE[k] * gradU[3]
        end
    end
    llbe.Hd[1, :] ./= llbe.Volumes
    llbe.Hd[2, :] ./= llbe.Volumes
    llbe.Hd[3, :] ./= llbe.Volumes

end # Magnetostatic field with FEM/BEM

# Anisotropy field [T]
function anisotropyField!(llbe::LLBe, mesh::MESH, M::Matrix{Float64})
    for i in 1:mesh.nv
        Msqrd::Float64 = dot(M[:, i], M[:, i])
        llbe.Han[:, i] .= mu0 * 2.0 * llbe.Kan/Msqrd *dot(M[:, i], llbe.uan) .* llbe.uan
    end
end # Anisotropy field [T]

# Exchange field [T]
function exchangeField!(llbe::LLBe, mesh::MESH, M::Matrix{Float64})
    llbe.Hex .= - mu0 * 2.0 * llbe.Kex .* (llbe.Stiffness*M')'
    for i in 1:mesh.nv
        Msqrd::Float64 = dot(M[:, i], M[:, i])
        llbe.Hex[:, i] ./= (0.25*Msqrd *llbe.scale^2) .* llbe.Volumes[i]
    end
end # Exchange field [T]

# Update each field contribution of the LLBe
function effectiveField!(llbe::LLBe, mesh::MESH, M::Matrix{Float64})
    magnetostaticField!(llbe, mesh, M)
    exchangeField!(llbe, mesh, M)
    anisotropyField!(llbe, mesh, M)

    llbe.Hef .= llbe.Ha + llbe.Hd + llbe.Hex + llbe.Han
end

# Compute the angle between two vectors
function getAngle(u, v)
    n::Float64 = clamp(dot(u, v)/(norm(u)*norm(v)), -1.0, 1.0)
    theta::Float64 = acos(n)
    return theta # Radians
end

# Dynamic relaxation based on W. Chen 1993 
function updateAngle(M, H, step::Float64)
    t0 = getAngle(M, H) # Angle before time step
    t = 2*atan(tan(0.5*t0)*exp(-norm(H) * step)) # Angle after time step
    return t # Radians
end

# Rotate M towards H
function rotateM!(M, H, step; tol = 1e-12)
    Ms = norm(M)
    if !(Ms > tol) # M too small to rotate
        return nothing
    end

    Hnorm = norm(H) # H too small to generate rotation
    if !(Hnorm > tol)
        return nothing
    end

    # Set H as one basis vector
    hhat = H / Hnorm

    # Component of M parallel to H
    Mpar = dot(M, hhat) * hhat

    # Perpendicular component in the plane spanned by M and H
    Mperp = M - Mpar

    # If M is already parallel or antiparallel to H, there is no unique
    # rotation plane. Leave M unchanged.
    if norm(Mperp) < tol
        return nothing
    end

    # Basis vector perpendicular to H
    uhat = Mperp / norm(Mperp)

    # Evolve the angle based on Chen 1993
    theta = updateAngle(M, H, step)

    # Update M
    M .= Ms * ( cos(theta) * hhat + sin(theta) * uhat )

    return nothing
end

function grow!(M, H, Meq::Spline1D, dt, Ms, beta=1.0)
    dF = 0.0

    # Check bounds of M
    norm_M = norm(M)
    if norm_M > Ms
        M .*= Ms/norm_M
        norm_M = Ms
    end

    dF = beta*(norm_M-Meq(norm(H)))

    # Update M
    M .-= dt * dF/norm_M * M

    # Check bounds of new M
    norm_M = norm(M)
    if norm_M > Ms
        M .*= Ms/norm_M
        norm_M = Ms
    end

    return dF
end

function runLLBe!(llbe::LLBe, 
                  mesh::MESH, 
                  M::Matrix{Float64}, 
                  Meq::Spline1D,
                  Ms::Float64;
                  nSteps = 5_000, 
                  verbose = false, 
                  saveDynamics=false,
                  maxTorque = 1e-9)

    # Update each field contribution
    effectiveField!(llbe, mesh, M)

    # Save <M>
    M_time = zeros(Float64, 4, nSteps)
    if saveDynamics
        M_avg = [0.0, 0.0, 0.0]
        for i in 1:mesh.nv
            M_avg += M[:, i]
        end
        M_avg[:] ./= mesh.nv

        M_time[1:3, 1] .= M_avg
        M_time[4, 1] = norm(M_avg)
    end

    # Run simulation
    dt = 0.0 # Keep the time-step outside the time-iteration scope
    for step in 2:nSteps

        # Compute the time-step based on H and M
        maxH = 0.0
        for i in 1:mesh.nv
            # t = getAngle(@view(M[:, i]), @view(llbe.Hef[:, i]))
            h = norm(llbe.Hef[:, i])
            maxH = max(h, maxH)
        end
            
        # dt_max = 2.0/h * log(tan((pi+maxStep)*0.25)) # Cap the time-step
        dt = 2.0/maxH * log(tan((pi+maxStep)*0.25))

        # Update the magnetization of each node
        torque = 0.0
        theta = 0.0     # [rad] Rotation
        dF_avg = 0.0
        for i in 1:mesh.nv

            # Internal field
            Hint = llbe.Ha[:, i] + llbe.Hd[:, i]

            # Update M
            rotateM!(@view(M[:, i]), @view(llbe.Hef[:, i]), dt*llbe.gilbert)
            dF = grow!(@view(M[:, i]), Hint, Meq, dt, Ms, llbe.bloch)
        
            # Convergence check
            dM_dt =  cross(M[:, i], llbe.Hef[:, i]) + 
                     llbe.gilbert/norm(M[:, i]) * cross(M[:, i], cross(M[:, i], llbe.Hef[:, i])) +
                     llbe.bloch/norm(M[:, i]) * dF * M[:, i]

            # torque = max(torque, norm(dM_dt))
            # theta = max(theta, getAngle(M[:, i], llbe.Hef[:, i])) # Rotation
            
            torque += norm(dM_dt)/mesh.nv
            theta  += getAngle(M[:, i], llbe.Hef[:, i])/mesh.nv # Rotation
            dF_avg += dF/mesh.nv

        end # Sweep the mesh nodes

        # Update effective field
        effectiveField!(llbe, mesh, M)

        verbose ? println("$step / $nSteps | dt = $dt |  <τ> = $torque , <θ> = $theta , <dF/dM> = $dF_avg") : nothing

        # <M>
        if saveDynamics
            M_avg = [0.0, 0.0, 0.0]
            for i in 1:mesh.nv
                M_avg += M[:, i]
            end
            M_avg[:] ./= mesh.nv

            M_time[1:3, step] .= M_avg
            M_time[4, step] = norm(M_avg)
        end

        # Convergence check
        if torque < maxTorque && theta < 2e-5
            println("Converged! τ < $maxTorque & θ < 2e-5 at time-step ", step)
            println("Maximum angle between M and H: ", theta*180.0/pi, " deg")
            nSteps = step
            break
        
        elseif !(step<nSteps)
            println("Reached max time-steps. Exiting.")
            println("<τ> = $torque & <θ>  = $theta & <dF/dM> = $dF_avg")
            break
        end

    end # Time-steps

    if saveDynamics
        M_time = M_time[:, 1:nSteps]
        return M_time
    else
        return nothing
    end

end # LLBe simulation with Chen_1993_IEEE algorithm
