// #include "cubifier.hpp"
// #include "constants.hpp"
// #include "ids.hpp"
// #include "signed_axis.hpp"
// #include <Eigen/Core>
// #include <Eigen/Sparse>

// #include <stdexcept>
// #include <string>
// #include <vtkCellType.h>
// #include <vtkDoubleArray.h>
// #include <vtkHexahedron.h>
// #include <vtkIntArray.h>
// #include <vtkNew.h>
// #include <vtkPointData.h>
// #include <vtkPoints.h>
// #include <vtkUnstructuredGrid.h>
// #include <vtkXMLUnstructuredGridWriter.h>

// #include <stdexcept>
// #include <vector>

// #include <array>
// #include <cassert>
// #include <vector>

// ElementMatrix Cubifier::computeHexaStiffness(const std::array<Vertex, 8> &X)
// {

//   constexpr double a = 0.5773502691896257645;

//   constexpr std::array<std::array<double, 3>, 8> signs = {{{{-1, -1, -1}},
//                                                            {{1, -1, -1}},
//                                                            {{1, 1, -1}},
//                                                            {{-1, 1, -1}},
//                                                            {{-1, -1, 1}},
//                                                            {{1, -1, 1}},
//                                                            {{1, 1, 1}},
//                                                            {{-1, 1, 1}}}};

//   ElementMatrix Ke = ElementMatrix::Zero();

//   for (double xi : {-a, a}) {
//     for (double eta : {-a, a}) {
//       for (double zeta : {-a, a}) {

//         // Shape function gradients in reference coordinates.
//         Eigen::Matrix<double, 8, 3> dN;

//         for (int i = 0; i < 8; ++i) {
//           const auto &s = signs[i];

//           const double sx = s[0];
//           const double sy = s[1];
//           const double sz = s[2];

//           dN(i, 0) = sx * (1.0 + sy * eta) * (1.0 + sz * zeta) / 8.0;

//           dN(i, 1) = sy * (1.0 + sx * xi) * (1.0 + sz * zeta) / 8.0;

//           dN(i, 2) = sz * (1.0 + sx * xi) * (1.0 + sy * eta) / 8.0;
//         }

//         // Geometric Jacobian: dx/d(xi, eta, zeta).
//         Eigen::Matrix3d J = Eigen::Matrix3d::Zero();

//         for (int i = 0; i < 8; ++i) {
//           J.noalias() += X[i] * dN.row(i);
//         }

//         const double detJ = J.determinant();

//         if (!std::isfinite(detJ) || detJ <= 1e-12) {
//           throw std::runtime_error("Invalid HEX8 Jacobian");
//         }

//         // Physical gradients:
//         // gradN = dN * J^{-1}.
//         //
//         // Solve J^T * gradN^T = dN^T instead of
//         // explicitly computing J.inverse().

//         Eigen::Matrix<double, 8, 3> gradN =
//             J.transpose().fullPivLu().solve(dN.transpose()).transpose();

//         // Integrate grad(N_i) . grad(N_j).
//         Ke.noalias() += gradN * gradN.transpose() * detJ;
//       }
//     }
//   }

//   return Ke;
// }

// void Cubifier::build() {

//   vertices.clear();
//   hexes.clear();
//   quads.clear();

//   const auto start = region.startVoxel;
//   const auto diff = region.endVoxel - start;

//   using NodeIdsTensor = Eigen::Tensor<NodeId, 3>;

//   NodeIdsTensor nodeIds(diff.x() + 1, diff.y() + 1, diff.z() + 1);

//   nodeIds.setConstant(NO_NODE);

//   // ------------------------------------------------------------
//   // 1. Create vertices and HEX8 elements
//   // ------------------------------------------------------------

//   const std::array<Eigen::Vector3i, 8> offsets = {{{0, 0, 0},
//                                                    {1, 0, 0},
//                                                    {1, 1, 0},
//                                                    {0, 1, 0},
//                                                    {0, 0, 1},
//                                                    {1, 0, 1},
//                                                    {1, 1, 1},
//                                                    {0, 1, 1}}};

//   for (const auto &voxel : region.voxels) {

//     Hex hex;

//     for (int i = 0; i < 8; ++i) {

//       const auto pos = voxel + offsets[i];

//       NodeId &id = nodeIds(pos.x() - start.x(), pos.y() - start.y(),
//                            pos.z() - start.z());

//       if (id == NO_NODE) {

//         id = static_cast<NodeId>(vertices.size());

//         vertices.push_back(Vertex(static_cast<double>(pos.x()),
//                                   static_cast<double>(pos.y()),
//                                   static_cast<double>(pos.z())));
//       }

//       hex[i] = id;
//     }

//     hexes.push_back(hex);
//   }

//   const NodeId n = static_cast<NodeId>(vertices.size());

//   if (n == 0) {
//     throw std::runtime_error("No vertices were generated");
//   }

//   // ------------------------------------------------------------
//   // 2. Initialize Dirichlet constraints
//   // ------------------------------------------------------------

//   constrained = Eigen::Matrix<bool, Eigen::Dynamic, 3>::Constant(n, 3,
//   false);

//   Eigen::MatrixXd boundaryValues = Eigen::MatrixXd::Zero(n, 3);

//   auto setConstraint = [&](NodeId id, int coordinate, double value) {
//     if (id >= n) {
//       throw std::runtime_error("Invalid boundary node ID");
//     }

//     if (constrained(id, coordinate)) {

//       const double error = std::abs(boundaryValues(id, coordinate) - value);

//       if (error > 1e-8) {
//         throw std::runtime_error("Inconsistent boundary constraints");
//       }

//     } else {

//       constrained(id, coordinate) = true;
//       boundaryValues(id, coordinate) = value;
//     }
//   };

//   // ------------------------------------------------------------
//   // 3. Process surface constraints
//   // ------------------------------------------------------------

//   for (const auto &sId : region.surfaceIds) {

//     const Surface &surface = surfaceMesh.surfaces[sId];

//     const int normal = static_cast<int>(surface.normal);

//     const double normalTarget = (surface.sign == POSITIVE) ? 1.0 : 0.0;

//     // Tangential axes.
//     const int axisU = (normal + 1) % 3;
//     const int axisV = (normal + 2) % 3;

//     // ----------------------------------------------------------
//     // 3.1 Find tangential interpolation bounds for internal
//     //     surfaces
//     // ----------------------------------------------------------

//     double minU = std::numeric_limits<double>::max();
//     double maxU = std::numeric_limits<double>::lowest();

//     double minV = std::numeric_limits<double>::max();
//     double maxV = std::numeric_limits<double>::lowest();

//     if (surface.isInternal) {

//       for (QuadId quadId : surface.quads) {

//         for (const auto surfaceNodeId : surfaceMesh.quads[quadId]) {

//           const auto &pos = surfaceMesh.nodes[surfaceNodeId].cast<double>();

//           minU = std::min(minU, pos[axisU]);
//           maxU = std::max(maxU, pos[axisU]);

//           minV = std::min(minV, pos[axisV]);
//           maxV = std::max(maxV, pos[axisV]);
//         }
//       }

//       if (!surface.quads.empty()) {

//         if (maxU - minU <= 1e-12 || maxV - minV <= 1e-12) {

//           throw std::runtime_error(
//               "Degenerate internal surface interpolation domain");
//         }
//       }
//     }

//     // ----------------------------------------------------------
//     // 3.2 Apply constraints to every surface quad
//     // ----------------------------------------------------------

//     for (QuadId quadId : surface.quads) {

//       std::array<NodeId, NB_NODE_PER_QUAD> quad;

//       size_t i = 0;

//       for (const auto surfaceNodeId : surfaceMesh.quads[quadId]) {

//         const auto &pos = surfaceMesh.nodes[surfaceNodeId];

//         const auto nodePos = pos - start;

//         const NodeId id = nodeIds(nodePos.x(), nodePos.y(), nodePos.z());

//         if (id == NO_NODE) {
//           throw std::runtime_error(
//               "Surface node does not belong to the voxel region");
//         }

//         quad[i++] = id;

//         // ------------------------------------------------------
//         // Always constrain the normal coordinate.
//         // ------------------------------------------------------

//         setConstraint(id, normal, normalTarget);

//         // ------------------------------------------------------
//         // Only internal surfaces constrain tangential
//         // coordinates.
//         // ------------------------------------------------------

//         if (surface.isInternal) {

//           const double u = (pos[axisU] - minU) / (maxU - minU);

//           const double v = (pos[axisV] - minV) / (maxV - minV);

//           setConstraint(id, axisU, u);
//           setConstraint(id, axisV, v);
//         }
//       }

//       quads.push_back(quad);
//     }
//   }

//   // ------------------------------------------------------------
//   // 4. Assemble global stiffness matrix
//   // ------------------------------------------------------------

//   std::vector<Eigen::Triplet<double>> triplets;

//   triplets.reserve(hexes.size() * 64);

//   for (const auto &hex : hexes) {

//     std::array<Vertex, 8> elementVertices;

//     for (int i = 0; i < 8; ++i) {
//       elementVertices[i] = vertices[hex[i]];
//     }

//     const ElementMatrix Ke = computeHexaStiffness(elementVertices);

//     for (int i = 0; i < 8; ++i) {
//       for (int j = 0; j < 8; ++j) {

//         triplets.emplace_back(hex[i], hex[j], Ke(i, j));
//       }
//     }
//   }

//   Eigen::SparseMatrix<double> K(n, n);

//   K.setFromTriplets(triplets.begin(), triplets.end());

//   K.makeCompressed();

//   // ------------------------------------------------------------
//   // 5. Solve independently for u, v and w
//   // ------------------------------------------------------------

//   Eigen::MatrixXd mappedVertices = Eigen::MatrixXd::Zero(n, 3);

//   for (int coordinate = 0; coordinate < 3; ++coordinate) {

//     std::vector<NodeId> interior;
//     std::vector<int> globalToInterior(n, -1);

//     // Find vertices whose current coordinate is unknown.
//     for (NodeId i = 0; i < n; ++i) {

//       if (!constrained(i, coordinate)) {

//         globalToInterior[i] = static_cast<int>(interior.size());

//         interior.push_back(i);
//       }
//     }

//     const int ni = static_cast<int>(interior.size());

//     // Store prescribed values.
//     for (NodeId i = 0; i < n; ++i) {

//       if (constrained(i, coordinate)) {

//         mappedVertices(i, coordinate) = boundaryValues(i, coordinate);
//       }
//     }

//     if (ni == 0) {
//       continue;
//     }

//     // ----------------------------------------------------------
//     // Build reduced system:
//     //
//     // K_II * x_I = -K_IB * x_B
//     // ----------------------------------------------------------

//     std::vector<Eigen::Triplet<double>> reducedTriplets;

//     Eigen::VectorXd rhs = Eigen::VectorXd::Zero(ni);

//     for (int i = 0; i < ni; ++i) {

//       const NodeId globalI = interior[i];

//       // Eigen's default SparseMatrix is column-major.
//       // InnerIterator(K, globalI) iterates column globalI.
//       // The varying index is it.row().
//       for (Eigen::SparseMatrix<double>::InnerIterator it(K, globalI); it;
//            ++it) {

//         const NodeId globalJ = it.row();

//         const double value = it.value();

//         if (constrained(globalJ, coordinate)) {

//           rhs[i] -= value * boundaryValues(globalJ, coordinate);

//         } else {

//           reducedTriplets.emplace_back(i, globalToInterior[globalJ], value);
//         }
//       }
//     }

//     Eigen::SparseMatrix<double> A(ni, ni);

//     A.setFromTriplets(reducedTriplets.begin(), reducedTriplets.end());

//     A.makeCompressed();

//     // ----------------------------------------------------------
//     // Solve
//     // ----------------------------------------------------------

//     // ----------------------------------------------------------
//     // Solve using Conjugate Gradient
//     // ----------------------------------------------------------

//     constexpr int MAX_ITERATIONS = 10000;
//     constexpr double TOLERANCE = 1e-10;

//     Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
//                              Eigen::Lower | Eigen::Upper,
//                              Eigen::IncompleteCholesky<double>>
//         solver;

//     solver.setMaxIterations(MAX_ITERATIONS);
//     solver.setTolerance(TOLERANCE);

//     solver.compute(A);

//     if (solver.info() != Eigen::Success) {
//       throw std::runtime_error(
//           "Failed to initialize conjugate gradient solver");
//     }

//     std::cout << "START SOLVE " << std::endl;
//     const Eigen::VectorXd solution = solver.solve(rhs);

//     if (solver.info() != Eigen::Success || !solution.allFinite()) {
//       throw std::runtime_error("Failed to solve harmonic system");
//     }

//     if (solver.iterations() >= MAX_ITERATIONS && solver.error() > TOLERANCE)
//     {
//       throw std::runtime_error(
//           "Conjugate gradient did not converge within iteration limit");
//     }

//     // ----------------------------------------------------------
//     // Store this coordinate
//     // ----------------------------------------------------------

//     for (int i = 0; i < ni; ++i) {

//       mappedVertices(interior[i], coordinate) = solution[i];
//     }
//   }

//   // ------------------------------------------------------------
//   // 6. Replace original coordinates with mapped coordinates
//   // ------------------------------------------------------------

//   for (NodeId i = 0; i < n; ++i) {

//     vertices[i] = mappedVertices.row(i).transpose();
//   }
// }

// #include <vtkCellData.h>
// #include <vtkIntArray.h>

// void Cubifier::exportMesh(std::string filename) const {
//   vtkNew<vtkPoints> points;
//   points->SetDataTypeToDouble();
//   points->SetNumberOfPoints(vertices.size());

//   // Add vertices.
//   for (std::size_t i = 0; i < vertices.size(); ++i) {
//     const auto &v = vertices[i] + region.parametricOffset.cast<double>();
//     points->SetPoint(i, v.x(), v.y(), v.z());
//   }

//   // Create unstructured grid.
//   vtkNew<vtkUnstructuredGrid> grid;
//   grid->SetPoints(points);

//   // Create alignment cell data.
//   vtkNew<vtkIntArray> alignment;
//   alignment->SetName("alignment");
//   alignment->SetNumberOfComponents(1);

//   vtkNew<vtkIdList> pointIds;

//   // Add hexahedral cells.
//   for (const auto &hex : hexes) {
//     pointIds->Reset();

//     for (const auto nodeId : hex) {
//       pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
//     }

//     grid->InsertNextCell(VTK_HEXAHEDRON, pointIds);

//     // All hexahedra have alignment -1.
//     alignment->InsertNextValue(-1);
//   }

//   // Add quadrilateral cells.
//   for (const auto &quad : quads) {
//     pointIds->Reset();

//     for (const auto nodeId : quad) {
//       pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
//     }

//     grid->InsertNextCell(VTK_QUAD, pointIds);

//     // Determine quad alignment.
//     const auto &v0 = vertices[quad[0]];

//     int axis = -1;

//     bool sameX = true;
//     bool sameY = true;
//     bool sameZ = true;

//     for (const auto nodeId : quad) {
//       const auto &v = vertices[nodeId];

//       sameX &= (v.x() == v0.x());
//       sameY &= (v.y() == v0.y());
//       sameZ &= (v.z() == v0.z());
//     }

//     if (sameX) {
//       axis = 0;
//     } else if (sameY) {
//       axis = 1;
//     } else if (sameZ) {
//       axis = 2;
//     }

//     alignment->InsertNextValue(axis);
//   }

//   // Attach alignment to cell data.
//   grid->GetCellData()->AddArray(alignment);

//   // Write VTU file.
//   vtkNew<vtkXMLUnstructuredGridWriter> writer;
//   writer->SetFileName(filename.c_str());
//   writer->SetInputData(grid);
//   writer->SetDataModeToBinary();

//   if (writer->Write() != 1) {
//     throw std::runtime_error("Failed to write mesh to " + filename);
//   }
// }
