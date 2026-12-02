/*
		Logic for 3D FEM 

	Requirements: 
		Eigen
		mesh.h
*/

#pragma once
#include "misc.h"
#include "mesh.h"

// FEM basis function
Eigen::Vector4d linearBasis3D(Eigen::Ref<Eigen::MatrixXd> p, Eigen::Ref<Eigen::Vector4i> nodes,int nd);

// Lagrange multiplier technique | Volume integral of basis function
Eigen::VectorXd lagrange(
					Eigen::Ref<Eigen::MatrixXi> t, 
					double* VE, int nv, int nt);

// Dense, element-wise stiffness matrix (computes P1 elements again)
Eigen::MatrixXd localStiffnessMatrix(MESH &mesh); // Local stiffness matrix

// Overload localStiffnessMatrix() to use pre-computed P1 elements
Eigen::MatrixXd localStiffnessMatrix(MESH &mesh,
								   	 Eigen::Ref<Eigen::MatrixXd> P1b,
								   	 Eigen::Ref<Eigen::MatrixXd> P1c,
									 Eigen::Ref<Eigen::MatrixXd> P1d);

// Global stiffness matrix (without pre-compute of local matrix; without integrand 'mu')
Eigen::SparseMatrix<double> stiffnessMatrix(MESH &mesh); // Sparse, global stiffness matrix

// Global stiffness matrix (without integrand 'mu')
Eigen::SparseMatrix<double> stiffnessMatrix(MESH &mesh,
											Eigen::Ref<Eigen::MatrixXd> Ak); // Sparse, global stiffness matrix

// Global stiffness matrix (with integrand 'mu')
Eigen::SparseMatrix<double> stiffnessMatrix(MESH &mesh, 
										    Eigen::Ref<Eigen::MatrixXd> Ak,
											std::vector<double> &mu); // Sparse, global stiffness matrix

// Boundary integral | Vector field boundary conditions
Eigen::VectorXd BoundaryIntegral(MESH &mesh, 
								 std::vector<double> &F,
								 int shell_id); // Integral over this boundary
