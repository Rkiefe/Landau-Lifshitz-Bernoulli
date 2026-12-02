#include "src/femeko.h"
#include <chrono> // For benchmarking

#include <fstream>
#include <string>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <iomanip>
#include <chrono>

#include "dierckx1d.h"

struct DATA
{
	std::vector<double> H;
	std::vector<double> M;
};

// Reads a two-column whitespace-separated file into an Eigen::MatrixXd.
DATA readMH(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("Cannot open file: " + path);
    }

    DATA data; // Prepare data struct
    std::string line;
    int lineNo = 0;

    while (std::getline(file, line)) {
        lineNo++;
        if (line.empty()) continue;

        std::istringstream iss(line);
        double h, m;
        if (!(iss >> h >> m)) {
            throw std::runtime_error(
                "Malformed line " + std::to_string(lineNo) + " in " + path);
        }
        data.M.push_back(m); // Update data struct
        data.H.push_back(h); // ...
    }

    return data;
}


// Positive angle between two vectors [0, pi]
double getAngle(Eigen::Ref<Eigen::Vector3d> u,
				Eigen::Ref<Eigen::Vector3d> v){

	double n = u.dot(v) / (u.norm() * v.norm());
	n = std::max(std::min(n, 1.0), -1.0);  // clamp n between -1 and 1

	return std::acos(n);
}

double updateAngle(Eigen::Ref<Eigen::Vector3d> M,
				   Eigen::Ref<Eigen::Vector3d> H,
				   double step) {
	// Angle before time-step
	double t0 = getAngle(M, H);

	// Angle after time-step
	double t = 2.0*std::atan( std::tan(0.5*t0) * std::exp(-H.norm()*step) );
	return t; 
}

void rotateM(Eigen::Ref<Eigen::Vector3d> M,
		     Eigen::Ref<Eigen::Vector3d> H,
			 double step){

	double tol = 1e-12;

	double Ms = M.norm();
	if(Ms < tol){
		return;
	}

	double norm_H = H.norm();
	if(norm_H < tol){
		return;
	}

	// Set H as one basis vector
	Eigen::Vector3d hhat {H[0]/norm_H, H[1]/norm_H, H[2]/norm_H};

	// Component of M parallel to H
	double MdotH = M.dot(hhat);
	Eigen::Vector3d Mpar {MdotH * hhat[0], MdotH * hhat[1], MdotH * hhat[2]};

	// Perpendicular component in the M,H plane 
	Eigen::Vector3d Mperp = M - Mpar;
	
	// If M is already (anti-)parallel to H, there is no unique rotation
	if(Mperp.norm() < tol){
		return;
	}

	// Basis vector perpendicular to H
	double norm_Mperp = Mperp.norm();
	Eigen::Vector3d uhat { Mperp[0]/norm_Mperp, Mperp[1]/norm_Mperp, Mperp[2]/norm_Mperp};

	// Evolve the angle based on Chen 1993
	double theta = updateAngle(M, H, step);

	// Update M
	M[0] = Ms * (std::cos(theta) * hhat[0] + std::sin(theta) * uhat[0]);
	M[1] = Ms * (std::cos(theta) * hhat[1] + std::sin(theta) * uhat[1]);
	M[2] = Ms * (std::cos(theta) * hhat[2] + std::sin(theta) * uhat[2]);
}

double growM(Eigen::Ref<Eigen::Vector3d> M,
		   Eigen::Ref<Eigen::Vector3d> Hint,
		   Spline1D& Meq,
		   double dt,
		   double Ms,
		   double beta){

	// Check if |M| > Ms
	double norm_M = M.norm();
	if(norm_M > Ms){
		M[0] *= Ms/norm_M;
		M[1] *= Ms/norm_M;
		M[2] *= Ms/norm_M;
		norm_M = Ms;
	}

	double dF = beta*(norm_M - Meq(Hint.norm()));

	// Update M
	M[0] -= dt * dF/norm_M * M[0];
	M[1] -= dt * dF/norm_M * M[1];
	M[2] -= dt * dF/norm_M * M[2];

	// Check if |M| > Ms
	norm_M = M.norm();
	if(norm_M > Ms){
	    M[0] *= Ms/norm_M;
	    M[1] *= Ms/norm_M;
	    M[2] *= Ms/norm_M;
	}

	return dF;
} // growM()

Eigen::Vector3d cross(Eigen::Ref<Eigen::Vector3d> x, 
		   			  Eigen::Ref<Eigen::Vector3d> y){
	Eigen::Vector3d out = x.cross(y);
	return out;
}

int main(void){

	// Read M-H curve
	DATA data = readMH("data/HM.txt"); // 2 by n, H 1st, M 2nd
	Spline1D spl(data.H, data.M, 1);

	double Ms = 1.61;
	double Kan = 4.9e6; // T=0 anisotropy [J/m3]

	// update anisotropy constant to target temperature
	Kan *= std::pow(data.M[0]/Ms, 10.0);

	println(Kan);

	// Create 3D model
	gmsh::initialize();

	// Keep the label of each cell added
	std::vector<std::pair<int, int>> cells;

	{ // Add a cuboid
		std::vector<double> position = {0.0, 0.0, 0.0};
		std::vector<double> dimensions = {1.0, 1.0, 1.0};
		addCuboid(position, dimensions, cells);
	}

	// Create the mesh
	// extendLocalRefinement(0.0);
	MESH mesh;
	Mesh(mesh, 0.125, 0.0, cells); // will call the Mesh2D() automatically

	print("\nNumber of elements: "); println(mesh.nt);
	print("Number of nodes: "); println(mesh.nv);
	print("Number of boundary elements: ");	println(mesh.ns);
	print("Number of elements in 'cells': "); println(mesh.nInside);
	print("Number of nodes in 'cells': "); println(mesh.nInsideNodes);
	// gmsh::fltk::run();
	gmsh::finalize();

	// Create LLBe struct
	LLBe llbe;

	llbe.Kan = Kan;
	llbe.uan = {0.0, 0.0, 1.0};

	// Prepare the magnetic field contributions
	llbe.Ha = Eigen::MatrixXd::Zero(3, mesh.nv); 	// Applied field
	llbe.Hd = Eigen::MatrixXd::Zero(3, mesh.nv); 	// Demagn field
	llbe.Han = Eigen::MatrixXd::Zero(3, mesh.nv); 	// Anisotropy field
	llbe.Hef = Eigen::MatrixXd::Zero(3, mesh.nv);	// Effective field

	// Get the linear basis function for each node of each element
	LagrangeElements P1;
	P1.a = Eigen::MatrixXd::Zero(4, mesh.nt);
	P1.b = Eigen::MatrixXd::Zero(4, mesh.nt);
	P1.c = Eigen::MatrixXd::Zero(4, mesh.nt);
	P1.d = Eigen::MatrixXd::Zero(4, mesh.nt);

	for(int k = 0; k<mesh.nt; k++){ // Each element
		for(int i = 0; i<4; i++){ // Each node of current element
			Eigen::Vector4d abcd = linearBasis3D(mesh.p, mesh.t.col(k), mesh.t(i, k));
			
			P1.a(i, k) = abcd(0);
			P1.b(i, k) = abcd(1);
			P1.c(i, k) = abcd(2);
			P1.d(i, k) = abcd(3);
		}
	}

	// Get the volume of each node
	llbe.Volumes = Eigen::VectorXd::Zero(mesh.nv);
	for(int k = 0; k<mesh.nt; k++){
		for(int i = 0; i<4; i++){
			llbe.Volumes(mesh.t(i, k)) += mesh.VE[k];
		}
	}	

	// Compute the FEM-BEM hybrid method for the demagnetizing field
	print("Computing A... ");
	Eigen::MatrixXd A = denseStiffnessMatrix(mesh, P1.b, P1.c, P1.d);
	println("Done.");
	
	{ // Compute the FEM-BEM matrices (but do not store them)
		
		print("Computing B... ");
		Eigen::MatrixXd B = Bmatrix(mesh);
		println("Done.");

		print("Computing C... ");
		Eigen::MatrixXd C = Cmatrix(mesh);
		println("Done.");
		
		print("Computing D... ");
		Eigen::MatrixXd D = Dmatrix(mesh);
		println("Done.");

		// Build the complete FEM-BEM matrix
		Eigen::MatrixXd LHS (mesh.nv+mesh.ns, mesh.nv+mesh.ns);
		for(int i = 0; i<mesh.nv; i++) {
			for(int j = 0; j<mesh.nv; j++) {
				LHS(i, j) = A(i, j); // Stiffness matrix Aij
			}
			for(int n = 0; n<mesh.ns; n++) {
				LHS(i, mesh.nv+n) = -B(i, n); // Boundary condition Bin
				LHS(mesh.nv+n, i) = C(n, i);  // Boundary coupling Cmj
			}		
		}
		// Add the boundary coupling Dmn to LHS
		for(int n = 0; n < mesh.ns; n++) {
			for(int m = 0; m<mesh.ns; m++) {
				LHS(mesh.nv+n, mesh.nv+m) = D(n, m);
			}
		}

		// Factorize LHS and store in the LLBe solver
		print("Factoriziang Dmag matrix... ");
		llbe.solver.compute(LHS);
		println("Done.");
	
	} // FEM-BEM matrices

	// Initial state of magnetization
	Eigen::MatrixXd M = Eigen::MatrixXd::Zero(3, mesh.nv);
	for(int i = 0; i<mesh.nv; i++){
		M(1, i) = 0.05*Ms;
	}

	// Applied Field span
	int N_fields = 41;
	double maxH = 1.0; // [T] Max of the Applied field range
	std::vector<double> Hspan(2*N_fields); // Down-Up
	{
		double step = 2.0*maxH/(N_fields-1);
		
		// Down-sweep
		Hspan[0] = maxH;
		Hspan[N_fields-1] = -maxH;
		for(int i = 1; i < N_fields-1; i++){
			Hspan[i] = maxH - i*step;
		}

		// Up-sweep
		Hspan[N_fields] = -maxH;
		Hspan[2*N_fields-1] = maxH;
		for(int i = N_fields+1; i<2*N_fields-1; i++){
			Hspan[i] = (i-N_fields)*step - maxH;
		}
	}

	std::vector<double> MH(Hspan.size());

	for(int iH = 0; iH < Hspan.size(); iH++){

		// Update the effective field
		for(int i = 0; i<mesh.nv; i++){ // Applied field
			llbe.Ha(2, i) = Hspan[iH];
		}
		effectiveField(llbe, mesh, P1, M);

		// Simulation setup
		double maxStep = 0.5; // [rad] Max rotation of M
		Eigen::Vector3d M_avg {0.0, 0.0, 0.0};

		int nSteps = 20000;
		double maxTorque = 1e-6;
		bool verbose = false;	// Print iteration information

		for(int step = 1; step<nSteps+1; step++){

			// Compute the time-step based on H
			double maxH = 0.0;
			for (int i = 0; i < mesh.nv; i++){
			    double h = llbe.Hef.col(i).norm();
			    maxH = std::max(h, maxH);
			}
			double dt = 2.0/maxH * std::log(std::tan((pi+maxStep)*0.25));

			// Update the magnetization
			double torque = 0.0;
			double theta = 0.0;

			for(int i = 0; i<mesh.nv; i++){

				// Internal field
				Eigen::Vector3d Hint = llbe.Ha.col(i) + llbe.Hd.col(i);

				// Update M
				rotateM(M.col(i), llbe.Hef.col(i), dt*llbe.gilbert);
				double dF = growM(M.col(i), Hint, spl, dt, Ms, llbe.bloch);

				// Convergence check
				Eigen::Vector3d dM_dt = cross(M.col(i), llbe.Hef.col(i));
				dM_dt += llbe.gilbert/M.col(i).norm() * cross(M.col(i), dM_dt);
				dM_dt += llbe.bloch * dF/M.col(i).norm() * M.col(i);

				torque = std::max(torque, dM_dt.norm() );
				theta = std::max(theta, getAngle(M.col(i), llbe.Hef.col(i)) );
			}

			// Update the effective field
			effectiveField(llbe, mesh, P1, M);

			// <M>
			M_avg.setZero();
			for(int i = 0; i<mesh.nv; i++){
				M_avg[0] += M(0, i);
				M_avg[1] += M(1, i);
				M_avg[2] += M(2, i);
			}
			M_avg[0] /= mesh.nv;
			M_avg[1] /= mesh.nv;
			M_avg[2] /= mesh.nv;

			if(verbose){
				print(step); print(" / "); print(nSteps); print(" | dt = "); print(dt);
				print(" | torque = "); print(torque);
				print(" , angle = "); println(theta*180.0/pi);
			}

			// Convergence check
			if(torque < maxTorque && theta < 2e-5){
				print("Converged! torque < "); print(maxTorque);
				print(" & angle < 2e-5 at time-step "); println(step);
				nSteps = step;
				break;
			}
			else if(!(step < nSteps)){
				println("Reached max time-steps. Exiting.");
				print("torque = "); print(torque);
				print(" & angle = "); println(theta);
			}
		
		} // Time iteration

		MH[iH] = M_avg[2];
	}

	print("Saving to .txt files... ");

	{ // Magnetization
		std::ofstream file("M.txt");
		if (file.is_open()) {
			for(double m : MH){
		    	file << m << std::endl;
			}
		    file.close();
		}
	}

	{ // Applied field
		std::ofstream file("H.txt");
		if (file.is_open()) {
			for(double h : Hspan){
		    	file << h << std::endl;
			}
		    file.close();
		}
	}

	// println("Done.");
	return 0;
}