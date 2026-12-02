#pragma once

#include "misc.h"
#include "mesh.h"

struct LagrangeElements // Linear basis function
{						// w = a + bx + cy + dz
	Eigen::MatrixXd a;
	Eigen::MatrixXd b;
	Eigen::MatrixXd c;
	Eigen::MatrixXd d;
};

struct LLBe
{	
	// Magnetocrystaline Anisotropy
	double Kan;
	Eigen::Vector3d uan;

	// Dampings
	double gilbert = 1.0; // Diffusion damping
	double bloch = 1.0;  // Longitudinal damping

	// Node volumes (box-method)
	Eigen::VectorXd Volumes;

	// Linear-solver method for the demag field
	Eigen::FullPivLU<Eigen::MatrixXd> solver;
	// Eigen::ColPivHouseholderQR<Eigen::MatrixXd> solver;
	// Eigen::PartialPivLU<Eigen::MatrixXd> solver;

	// Demagnetizing field
	Eigen::MatrixXd Ha;  // Applied field 	| 3 by mesh.nv
	Eigen::MatrixXd Hd;  // Demag. field 	| 3 by mesh.nv
	Eigen::MatrixXd Han; // Aniso. Field 	| 3 by mesh.nv
	Eigen::MatrixXd Hef; // Effec. field 	| 3 by mesh.nv

};

void magnetostaticField(LLBe &llbe, MESH &mesh, LagrangeElements &P1, Eigen::Ref<Eigen::MatrixXd> M);
void anisotropyField(LLBe &llbe, MESH &mesh, Eigen::Ref<Eigen::MatrixXd> M);
void effectiveField(LLBe &llbe, MESH &mesh, LagrangeElements &P1, Eigen::Ref<Eigen::MatrixXd> M);