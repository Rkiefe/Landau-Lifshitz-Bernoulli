#pragma once

// Common includes
#include <iostream>
#include <cmath>
#include <vector>
#include <array>
#include <utility>
#include <set>
#include <stdexcept>
#include <fstream>

// Include Eigen (dense and sparse)
#include "../extern/eigen/Eigen/Dense"
#include "../extern/eigen/Eigen/Sparse"

inline constexpr double pi = 3.14159265358979323846;
inline constexpr double mu0 = pi*4e-7;
inline constexpr double muB = 9.274e-24; // [J/T] Bohr magneton
inline constexpr double kB = 1.380649e-23; 		// [J/K] Boltzmann constant
inline constexpr double avogadro = 6.02214076e23; 	// Particles per mol

// cout wrapper
template<typename T>
void print(T input){
	std::cout << input;
}

// cout wrapper with \n
template <typename T>
void println(T input){
	std::cout << input << std::endl;
}
