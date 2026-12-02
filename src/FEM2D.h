/*
		Logic for 2D FEM
	
	Requirements:
		Eigen
		mesh.h
*/

#pragma once
#include "misc.h"
#include "mesh.h"

// Linear basis function in global coordinates
Eigen::Vector3d linearBasis2D(Eigen::Ref<Eigen::MatrixXd> p, Eigen::Vector3i nodes, int nd);

// Build the local stiffness matrix
// Requires the pre-computed linear basis coefficients P1b and P1c (does not need P1a)
Eigen::MatrixXd localStiffnessMatrix2D(MESH &mesh,
									   Eigen::Ref<Eigen::MatrixXd> P1b,
									   Eigen::Ref<Eigen::MatrixXd> P1c);
// Build the sparse stiffness matrix 
// Requires the pre-computed local stiffness matrix
Eigen::SparseMatrix<double> stiffnessMatrix2D(MESH &mesh,
											  Eigen::Ref<Eigen::MatrixXd> Ak,
											  std::vector<double> &mu);
