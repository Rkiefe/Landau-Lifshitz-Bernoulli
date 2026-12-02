#pragma once
#include "misc.h"

struct MFT
{
	double Ms;
	double Nv;
	double T0;
	double J;
	double eta = 0.0;
	double elasticity = 0.0;
	double beta = 0.0;
	double Kan = 0.0;
	std::vector<double> uan {0.0, 0.0, 0.0};
};

std::vector<double> range(double x0, double xf, int N);

void setMFT(MFT &data, double Ms, double Nv, double T0, double J, double eta, double beta, double Kan, std::vector<double> &uan);

double coth(double x);

double Bj(double J, double x);

double getEntropy(MFT &data, double m);

double exchangeEnergy(MFT &data, double m, double v);

double strainEnergy(MFT &data, double v);

double anisotropyEnergy(MFT &data, double m, double phi);

// missing vector form of the anisotropy energy

double freeEnergy(MFT &data, double H, double T, double m, double v, double phi, double theta);
double freeEnergy(MFT &data, double H, double T, double m, double theta);

std::array<double, 3> directVolumeMin(MFT &data, double h, double t, double theta);
