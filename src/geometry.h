#pragma once

#include "misc.h"
#include <gmsh.h>

// Add a center-based rectangle
int addRectangle(std::vector<double> &position, 
				 std::vector<double> &dimensions,
				 std::vector<std::pair<int, int>> &cells);

// Add a center-based rectangle. Does not upodate a array of cell IDs
int addRectangle(std::vector<double> &position, 
				 std::vector<double> &dimensions);

// Add center-based disk and include the new cell ID
int addDisk(std::vector<double> &position, double radius,
			std::vector<std::pair<int, int>> &cells);

// Add center-based disk. Does not upodate a array of cell IDs
int addDisk(std::vector<double> &position, double radius);

// Add a cuboid based on its center and include the new cell ID
int addCuboid(std::vector<double> &position, 
			  std::vector<double> &dimensions,
			  std::vector<std::pair<int, int>> &cells);

// Add a cuboid based on its center. Does not update the array of cells
int addCuboid(std::vector<double> &position, 
			  std::vector<double> &dimensions);

// Add a sphere and upodate the array of cells
int addSphere(std::vector<double> &position, double radius,
			  std::vector<std::pair<int, int>> &cells);

// Add a sphere. Does not upodate the array of cells
int addSphere(std::vector<double> &position, double radius);


// Fragment the geometry to make a conforming mesh
int unifyModel(std::vector<std::pair<int, int>> &cells);
