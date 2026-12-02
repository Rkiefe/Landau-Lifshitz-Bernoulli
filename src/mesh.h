#pragma once
#include "misc.h"
#include <gmsh.h>

// Creates a mesh and outputs a struct with the data in a more familiar format

struct MESH
{
	int nv; // Number of nodes
	int nt; // Number of elements
	Eigen::MatrixXd p; // Mesh node coordinates | 3 by nv
	Eigen::MatrixXi t; // Mesh node connectivity| 3 by nt

	int ns; // Number of boundary elements
	Eigen::MatrixXi surfaceT; // Boundary elements connectivity (3 by ns)

	std::vector<int> InsideElements; // Elements tags for the volumes in 'cells'
	std::vector<int> InsideNodes; 	 // Node tags for the volumes in 'cells'

	int nInside; 	  // Number of elements in 'InsideElements'
	int nInsideNodes; // Number of nodes in 'InsideNodes'

	Eigen::MatrixXd normal; // Normal to boundary element

	std::vector<double> VE; // Volume of each element (triangle area in 2D)
	std::vector<double> AE; // Area of each element (line length in 2D)
};


// Set mesh extension to on/off (default off)
void extendLocalRefinement(double input);

void setDistanceField(int distance_field, 
					  double meshSize, double localSize, 
					  double refineRange);

void refineCell(std::vector<std::pair<int, int>> &cell,
				double localSize, double meshSize);

// Area of surface triangle
double areaTriangle(Eigen::Ref<Eigen::MatrixXd> p, int i0, int i1, int i2);

Eigen::Vector2d normalEdge(Eigen::Ref<Eigen::MatrixXd> p, 
						   Eigen::Vector3i nds); // size 3 because an edge holds the Boundary ID

// Normal to surface triangle
Eigen::Vector3d normalSurface(Eigen::Ref<Eigen::MatrixXd> p, 
							  Eigen::Vector4i nds); // size 4 because surfaceT holds 3 nodes + boundary ID

// Volume of the tetrahedron defined by 4 points
double elementVolume(Eigen::Ref<Eigen::MatrixXd> p, 
					 Eigen::Vector4i nds);

// Generate 2D mesh
void Mesh2D(  MESH& mesh, // Populate this mesh struct
			  double meshSize, 
			  double localSize,
			  std::vector<std::pair<int, int>> &cells);

// Generate mesh (can move to Mesh2D depending on 'cells')
void Mesh( MESH& mesh, // Populate this mesh struct
		   double meshSize, 
		   double localSize,
		   std::vector<std::pair<int, int>> &cells); // Mesh() (and move to Mesh2D() if dim = 2)