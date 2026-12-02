#include "misc.h"
#include "mesh.h"

// Precision 4
void GaussQuadrature2D(Eigen::Ref<Eigen::VectorXd> weights,
                       Eigen::Ref<Eigen::MatrixXd> points);


// Map 3D triangle to reference triangle (2D plane)
Eigen::Vector3d map_to_ref_triangle(Eigen::Ref<Eigen::Vector3d> p1, // Original 3D triangle
                                    Eigen::Ref<Eigen::Vector3d> p2,
                                    Eigen::Ref<Eigen::Vector3d> p3,
                                    double eps, // Reference triangle 2D coords (eps, eta)
                                    double eta);

// Stiffness matrix (using dense data format)
Eigen::MatrixXd denseStiffnessMatrix(MESH &mesh,
                                     Eigen::Ref<Eigen::MatrixXd> P1b,
                                     Eigen::Ref<Eigen::MatrixXd> P1c,
                                     Eigen::Ref<Eigen::MatrixXd> P1d);

// FEM matrix (boundary condition)
Eigen::MatrixXd Bmatrix(MESH &mesh);

// FEM-BEM coupling Cmj (surface elements and mesh nodes)
Eigen::MatrixXd Cmatrix(MESH &mesh);

// FEM-BEM coupling Dmn | surface elements <-> surface elements
Eigen::MatrixXd Dmatrix(MESH &mesh);
