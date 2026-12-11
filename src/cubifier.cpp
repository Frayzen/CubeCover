#include "cubifier.hpp"
#include "ids.hpp"
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/LU>
#include <Eigen/Sparse>

#include <algorithm>
#include <map>
#include <queue>
#include <stdexcept>
#include <string>
#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkHexahedron.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <stdexcept>
#include <vector>

#include <array>
#include <cassert>
#include <vector>

namespace {

// ------------------------------------------------------------
// Solves the scalar Laplace equation K x = 0 on the graph of the
// stiffness matrix K.
//
// Nodes flagged in `isDirichlet` keep their value in `values`. Every
// other node connected to a Dirichlet node through K is solved with
// the conjugate gradient method and becomes Dirichlet as well. Nodes
// in components without any Dirichlet node are left untouched: they
// stay free for the volume stage.
// ------------------------------------------------------------

void solveLaplacianField(const Eigen::SparseMatrix<double> &K,
                         std::vector<bool> &isDirichlet,
                         std::vector<double> &values) {

  const NodeId n = static_cast<NodeId>(K.rows());

  // Nodes connected to at least one Dirichlet node.
  std::vector<bool> connected(n, false);

  std::queue<NodeId> pending;

  for (NodeId i = 0; i < n; ++i) {

    if (!isDirichlet[i])
      continue;

    connected[i] = true;
    pending.push(i);
  }

  while (!pending.empty()) {

    const NodeId current = pending.front();
    pending.pop();

    // K is symmetric, so column `current` lists its neighbours.
    for (Eigen::SparseMatrix<double>::InnerIterator it(K, current); it; ++it) {

      const NodeId neighbour = it.row();

      if (connected[neighbour])
        continue;

      connected[neighbour] = true;
      pending.push(neighbour);
    }
  }

  std::vector<NodeId> unknowns;
  std::vector<int> globalToUnknown(n, -1);

  for (NodeId i = 0; i < n; ++i) {

    if (isDirichlet[i] || !connected[i])
      continue;

    globalToUnknown[i] = static_cast<int>(unknowns.size());
    unknowns.push_back(i);
  }

  if (unknowns.empty())
    return;

  // ----------------------------------------------------------
  // Build reduced system:
  //
  // K_II * x_I = -K_IB * x_B
  // ----------------------------------------------------------

  std::vector<Eigen::Triplet<double>> reducedTriplets;

  Eigen::VectorXd rhs = Eigen::VectorXd::Zero(unknowns.size());

  for (size_t i = 0; i < unknowns.size(); ++i) {

    const NodeId globalI = unknowns[i];

    // Eigen's default SparseMatrix is column-major.
    // InnerIterator(K, globalI) iterates column globalI.
    // The varying index is it.row().
    for (Eigen::SparseMatrix<double>::InnerIterator it(K, globalI); it; ++it) {

      const NodeId globalJ = it.row();

      const double value = it.value();

      if (isDirichlet[globalJ]) {

        rhs[i] -= value * values[globalJ];

      } else if (globalToUnknown[globalJ] >= 0) {

        reducedTriplets.emplace_back(i, globalToUnknown[globalJ], value);
      }
    }
  }

  Eigen::SparseMatrix<double> A(unknowns.size(), unknowns.size());

  A.setFromTriplets(reducedTriplets.begin(), reducedTriplets.end());

  A.makeCompressed();

  // ----------------------------------------------------------
  // Solve using Conjugate Gradient
  // ----------------------------------------------------------

  constexpr int MAX_ITERATIONS = 10000;
  constexpr double TOLERANCE = 1e-10;

  Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                           Eigen::Lower | Eigen::Upper,
                           Eigen::IncompleteCholesky<double>>
      solver;

  solver.setMaxIterations(MAX_ITERATIONS);
  solver.setTolerance(TOLERANCE);

  solver.compute(A);

  if (solver.info() != Eigen::Success) {
    throw std::runtime_error(
        "Failed to initialize surface conjugate gradient solver");
  }

  const Eigen::VectorXd solution = solver.solve(rhs);

  if (solver.info() != Eigen::Success || !solution.allFinite()) {
    throw std::runtime_error("Failed to solve surface harmonic system");
  }

  if (solver.iterations() >= MAX_ITERATIONS && solver.error() > TOLERANCE) {
    throw std::runtime_error(
        "Surface conjugate gradient did not converge within iteration limit");
  }

  for (size_t i = 0; i < unknowns.size(); ++i) {
    values[unknowns[i]] = solution[i];
    isDirichlet[unknowns[i]] = true;
  }
}

} // namespace

ElementMatrix Cubifier::computeHexaStiffness(const std::array<Vertex, 8> &X) {

  constexpr double a = 0.5773502691896257645;

  constexpr std::array<std::array<double, 3>, 8> signs = {{{{-1, -1, -1}},
                                                           {{1, -1, -1}},
                                                           {{1, 1, -1}},
                                                           {{-1, 1, -1}},
                                                           {{-1, -1, 1}},
                                                           {{1, -1, 1}},
                                                           {{1, 1, 1}},
                                                           {{-1, 1, 1}}}};

  ElementMatrix Ke = ElementMatrix::Zero();

  for (double xi : {-a, a}) {
    for (double eta : {-a, a}) {
      for (double zeta : {-a, a}) {

        // Shape function gradients in reference coordinates.
        Eigen::Matrix<double, 8, 3> dN;

        for (int i = 0; i < 8; ++i) {
          const auto &s = signs[i];

          const double sx = s[0];
          const double sy = s[1];
          const double sz = s[2];

          dN(i, 0) = sx * (1.0 + sy * eta) * (1.0 + sz * zeta) / 8.0;

          dN(i, 1) = sy * (1.0 + sx * xi) * (1.0 + sz * zeta) / 8.0;

          dN(i, 2) = sz * (1.0 + sx * xi) * (1.0 + sy * eta) / 8.0;
        }

        // Geometric Jacobian: dx/d(xi, eta, zeta).
        Eigen::Matrix3d J = Eigen::Matrix3d::Zero();

        for (int i = 0; i < 8; ++i) {
          J.noalias() += X[i] * dN.row(i);
        }

        const double detJ = J.determinant();

        if (!std::isfinite(detJ) || detJ <= 1e-12) {
          throw std::runtime_error("Invalid HEX8 Jacobian");
        }

        // Physical gradients:
        // gradN = dN * J^{-1}.
        //
        // Solve J^T * gradN^T = dN^T instead of
        // explicitly computing J.inverse().

        Eigen::Matrix<double, 8, 3> gradN =
            J.transpose().fullPivLu().solve(dN.transpose()).transpose();

        // Integrate grad(N_i) . grad(N_j).
        Ke.noalias() += gradN * gradN.transpose() * detJ;
      }
    }
  }

  return Ke;
}

void Cubifier::build() {

  vertices.clear();
  hexes.clear();
  quads.clear();

  const auto start = region.startVoxel;
  const auto diff = region.endVoxel - start;

  using NodeIdsTensor = Eigen::Tensor<NodeId, 3>;

  NodeIdsTensor nodeIds(diff.x() + 1, diff.y() + 1, diff.z() + 1);

  nodeIds.setConstant(NO_NODE);

  // ------------------------------------------------------------
  // 1. Create vertices and HEX8 elements
  // ------------------------------------------------------------

  const std::array<Eigen::Vector3i, 8> offsets = {{{0, 0, 0},
                                                   {1, 0, 0},
                                                   {1, 1, 0},
                                                   {0, 1, 0},
                                                   {0, 0, 1},
                                                   {1, 0, 1},
                                                   {1, 1, 1},
                                                   {0, 1, 1}}};

  for (const auto &voxel : region.voxels) {

    Hex hex;

    for (int i = 0; i < 8; ++i) {

      const auto pos = voxel + offsets[i];

      NodeId &id = nodeIds(pos.x() - start.x(), pos.y() - start.y(),
                           pos.z() - start.z());

      if (id == NO_NODE) {

        id = static_cast<NodeId>(vertices.size());

        vertices.push_back(Vertex(static_cast<double>(pos.x()),
                                  static_cast<double>(pos.y()),
                                  static_cast<double>(pos.z())));
      }

      hex[i] = id;
    }

    hexes.push_back(hex);
  }

  const NodeId n = static_cast<NodeId>(vertices.size());

  if (n == 0) {
    throw std::runtime_error("No vertices were generated");
  }

  // ------------------------------------------------------------
  // 2. Initialize Dirichlet constraints
  // ------------------------------------------------------------

  constrained = Eigen::Matrix<bool, Eigen::Dynamic, 3>::Constant(n, 3, false);

  Eigen::MatrixXd boundaryValues = Eigen::MatrixXd::Zero(n, 3);

  auto setConstraint = [&](NodeId id, int coordinate, double value) {
    if (id >= n) {
      throw std::runtime_error("Invalid boundary node ID");
    }

    if (constrained(id, coordinate)) {

      const double error = std::abs(boundaryValues(id, coordinate) - value);

      // if (error > 1e-8) {
      //   throw std::runtime_error("Inconsistent boundary constraints");
      // }

    } else {

      constrained(id, coordinate) = true;
      boundaryValues(id, coordinate) = value;
    }
  };

  // ------------------------------------------------------------
  // 3. Surface parametrization
  //
  // The Laplacian is first solved on the boundary quads. The boundary
  // of each surface patch (the paths between the region corners) is
  // pinned to the edges of the parametric unit cube, and the remaining
  // surface nodes are solved harmonically. The position of each node
  // is then enforced as a Dirichlet constraint for the volume
  // Laplacian.
  // ------------------------------------------------------------

  const NodeId nbSurfaceNodes = static_cast<NodeId>(surfaceMesh.nodes.size());

  // Per surface node and coordinate: is the coordinate fixed, and to
  // which value.
  std::vector<std::vector<bool>> surfaceFixed(
      3, std::vector<bool>(static_cast<size_t>(nbSurfaceNodes), false));

  std::vector<std::vector<double>> surfaceValue(
      3, std::vector<double>(static_cast<size_t>(nbSurfaceNodes), 0.0));

  auto setSurfaceConstraint = [&](NodeId node, int coordinate, double value) {
    if (node >= nbSurfaceNodes) {
      throw std::runtime_error("Invalid surface node ID");
    }

    if (surfaceFixed[coordinate][node]) {

      // if (std::abs(surfaceValue[coordinate][node] - value) > 1e-8) {
      //   throw std::runtime_error("Inconsistent surface constraints");
      // }

    } else {

      surfaceFixed[coordinate][node] = true;
      surfaceValue[coordinate][node] = value;
    }
  };

  // ----------------------------------------------------------
  // 3.1 Parametric position of the path nodes
  // ----------------------------------------------------------

  // Local index of a dual region inside the primal region.
  auto localDualRegionIndex = [&](DualRegionId dualRegionId) -> size_t {
    const auto it = std::find(region.dualRegions.begin(),
                              region.dualRegions.end(), dualRegionId);

    if (it == region.dualRegions.end()) {
      throw std::runtime_error("Path dual region outside the primal region");
    }

    return static_cast<size_t>(it - region.dualRegions.begin());
  };

  // The primal region maps to the unit cube: a corner dual region
  // lies on the low (0) or high (1) side of each axis depending on
  // its normals.
  auto parametricCorner = [&](DualRegionId dualRegionId) -> Vertex {
    const auto normals = region.getRegionNormals(dualRegionId);

    Vertex corner = Vertex::Zero();

    for (Axis a = 0; a < DIMENSION; ++a) {
      corner[a] = (normals[a] == NEGATIVE) ? 0.0 : 1.0;
    }

    return corner;
  };

  std::map<NodeId, Vertex> pathPositions;

  for (const SurfacePath &path : surfaceMesh.paths) {

    if (path.edges.empty()) {
      continue;
    }

    const Vertex firstCorner = parametricCorner(path.regions[0]);
    const Vertex secondCorner = parametricCorner(path.regions[1]);

    // Walk the path from its first corner to its second corner.
    NodeId current =
        surfaceMesh.regionCorners[localDualRegionIndex(path.regions[0])];

    std::vector<NodeId> pathNodes{current};

    for (EdgeId edgeId : path.edges) {

      const Edge &edge = surfaceMesh.edges[edgeId];

      if (edge[0] != current && edge[1] != current) {
        throw std::runtime_error("Non contiguous path");
      }

      current = (edge[0] == current) ? edge[1] : edge[0];

      pathNodes.push_back(current);
    }

    if (current !=
        surfaceMesh.regionCorners[localDualRegionIndex(path.regions[1])]) {
      throw std::runtime_error("Path does not end on its second corner");
    }

    // A path is an edge of the parametric cube: only the coordinate
    // along its axis varies (linearly), the others are constant.
    const double nbEdges = static_cast<double>(pathNodes.size() - 1);

    for (size_t k = 0; k < pathNodes.size(); ++k) {

      Vertex position = firstCorner;

      position[path.normal] =
          firstCorner[path.normal] +
          (static_cast<double>(k) / nbEdges) *
              (secondCorner[path.normal] - firstCorner[path.normal]);

      const auto [it, inserted] = pathPositions.emplace(pathNodes[k], position);

      // if (!inserted && (it->second - position).cwiseAbs().maxCoeff() > 1e-8)
      // {
      //   throw std::runtime_error("Inconsistent path parametrization");
      // }
    }
  }

  // ----------------------------------------------------------
  // 3.2 Dirichlet data for the surface Laplacian
  // ----------------------------------------------------------

  // Path nodes are fully positioned.
  for (const auto &[node, position] : pathPositions) {
    for (int coordinate = 0; coordinate < 3; ++coordinate) {
      setSurfaceConstraint(node, coordinate, position[coordinate]);
    }
  }

  // Every surface pins the normal coordinate of its nodes.
  for (const Surface &surface : surfaceMesh.surfaces) {

    const double normalTarget = (surface.sign == POSITIVE) ? 1.0 : 0.0;

    for (QuadId quadId : surface.quads) {
      for (const auto surfaceNodeId : surfaceMesh.quads[quadId]) {
        setSurfaceConstraint(surfaceNodeId, surface.normal, normalTarget);
      }
    }
  }

  // ----------------------------------------------------------
  // 3.3 Assemble the surface Laplacian on the boundary quads
  // ----------------------------------------------------------

  // Every boundary quad is a unit square of the voxel grid, so its Q1
  // Laplace stiffness is the same constant matrix: 2/3 on the diagonal,
  // -1/6 between edge neighbours and -1/3 between diagonal neighbours.
  Eigen::Matrix4d quadStiffness;
  quadStiffness << 4, -1, -2, -1, -1, 4, -1, -2, -2, -1, 4, -1, -1, -2, -1, 4;
  quadStiffness /= 6.0;

  std::vector<Eigen::Triplet<double>> surfaceTriplets;

  surfaceTriplets.reserve(surfaceMesh.quads.size() * 16);

  for (const Quad &quad : surfaceMesh.quads) {

    for (int i = 0; i < 4; ++i) {
      for (int j = 0; j < 4; ++j) {
        surfaceTriplets.emplace_back(quad[i], quad[j], quadStiffness(i, j));
      }
    }
  }

  Eigen::SparseMatrix<double> surfaceK(nbSurfaceNodes, nbSurfaceNodes);

  surfaceK.setFromTriplets(surfaceTriplets.begin(), surfaceTriplets.end());

  surfaceK.makeCompressed();

  // ----------------------------------------------------------
  // 3.4 Solve the surface Laplacian for each coordinate
  // ----------------------------------------------------------

  for (int coordinate = 0; coordinate < 3; ++coordinate) {

    solveLaplacianField(surfaceK, surfaceFixed[coordinate],
                        surfaceValue[coordinate]);
  }

  // ----------------------------------------------------------
  // 3.5 Enforce the position of each surface node
  // ----------------------------------------------------------

  for (const Surface &surface : surfaceMesh.surfaces) {

    for (QuadId quadId : surface.quads) {

      std::array<NodeId, NB_NODE_PER_QUAD> quad;

      size_t i = 0;

      for (const auto surfaceNodeId : surfaceMesh.quads[quadId]) {

        const auto &pos = surfaceMesh.nodes[surfaceNodeId];

        const auto nodePos = pos - start;

        const NodeId id = nodeIds(nodePos.x(), nodePos.y(), nodePos.z());

        if (id == NO_NODE) {
          throw std::runtime_error(
              "Surface node does not belong to the voxel region");
        }

        quad[i++] = id;

        for (int coordinate = 0; coordinate < 3; ++coordinate) {

          if (!surfaceFixed[coordinate][surfaceNodeId]) {
            continue;
          }

          setConstraint(id, coordinate,
                        surfaceValue[coordinate][surfaceNodeId]);
        }
      }

      quads.push_back(quad);
    }
  }

  // ------------------------------------------------------------
  // 4. Assemble global stiffness matrix
  // ------------------------------------------------------------

  std::vector<Eigen::Triplet<double>> triplets;

  triplets.reserve(hexes.size() * 64);

  for (const auto &hex : hexes) {

    std::array<Vertex, 8> elementVertices;

    for (int i = 0; i < 8; ++i) {
      elementVertices[i] = vertices[hex[i]];
    }

    const ElementMatrix Ke = computeHexaStiffness(elementVertices);

    for (int i = 0; i < 8; ++i) {
      for (int j = 0; j < 8; ++j) {

        triplets.emplace_back(hex[i], hex[j], Ke(i, j));
      }
    }
  }

  Eigen::SparseMatrix<double> K(n, n);

  K.setFromTriplets(triplets.begin(), triplets.end());

  K.makeCompressed();

  // ------------------------------------------------------------
  // 5. Solve independently for u, v and w
  // ------------------------------------------------------------

  Eigen::MatrixXd mappedVertices = Eigen::MatrixXd::Zero(n, 3);

  for (int coordinate = 0; coordinate < 3; ++coordinate) {

    std::vector<NodeId> interior;
    std::vector<int> globalToInterior(n, -1);

    // Find vertices whose current coordinate is unknown.
    for (NodeId i = 0; i < n; ++i) {

      if (!constrained(i, coordinate)) {

        globalToInterior[i] = static_cast<int>(interior.size());

        interior.push_back(i);
      }
    }

    const int ni = static_cast<int>(interior.size());

    // Store prescribed values.
    for (NodeId i = 0; i < n; ++i) {

      if (constrained(i, coordinate)) {

        mappedVertices(i, coordinate) = boundaryValues(i, coordinate);
      }
    }

    if (ni == 0) {
      continue;
    }

    // ----------------------------------------------------------
    // Build reduced system:
    //
    // K_II * x_I = -K_IB * x_B
    // ----------------------------------------------------------

    std::vector<Eigen::Triplet<double>> reducedTriplets;

    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(ni);

    for (int i = 0; i < ni; ++i) {

      const NodeId globalI = interior[i];

      // Eigen's default SparseMatrix is column-major.
      // InnerIterator(K, globalI) iterates column globalI.
      // The varying index is it.row().
      for (Eigen::SparseMatrix<double>::InnerIterator it(K, globalI); it;
           ++it) {

        const NodeId globalJ = it.row();

        const double value = it.value();

        if (constrained(globalJ, coordinate)) {

          rhs[i] -= value * boundaryValues(globalJ, coordinate);

        } else {

          reducedTriplets.emplace_back(i, globalToInterior[globalJ], value);
        }
      }
    }

    Eigen::SparseMatrix<double> A(ni, ni);

    A.setFromTriplets(reducedTriplets.begin(), reducedTriplets.end());

    A.makeCompressed();

    // ----------------------------------------------------------
    // Solve
    // ----------------------------------------------------------

    // ----------------------------------------------------------
    // Solve using Conjugate Gradient
    // ----------------------------------------------------------

    constexpr int MAX_ITERATIONS = 10000;
    constexpr double TOLERANCE = 1e-10;

    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                             Eigen::Lower | Eigen::Upper,
                             Eigen::IncompleteCholesky<double>>
        solver;

    solver.setMaxIterations(MAX_ITERATIONS);
    solver.setTolerance(TOLERANCE);

    solver.compute(A);

    if (solver.info() != Eigen::Success) {
      throw std::runtime_error(
          "Failed to initialize conjugate gradient solver");
    }

    const Eigen::VectorXd solution = solver.solve(rhs);

    if (solver.info() != Eigen::Success || !solution.allFinite()) {
      throw std::runtime_error("Failed to solve harmonic system");
    }

    if (solver.iterations() >= MAX_ITERATIONS && solver.error() > TOLERANCE) {
      throw std::runtime_error(
          "Conjugate gradient did not converge within iteration limit");
    }

    // ----------------------------------------------------------
    // Store this coordinate
    // ----------------------------------------------------------

    for (int i = 0; i < ni; ++i) {

      mappedVertices(interior[i], coordinate) = solution[i];
    }
  }

  std::cout << "SOLVED " << std::endl;

  // ------------------------------------------------------------
  // 6. Replace original coordinates with mapped coordinates
  // ------------------------------------------------------------

  for (NodeId i = 0; i < n; ++i) {

    vertices[i] = mappedVertices.row(i).transpose();
  }
}

#include <vtkCellData.h>
#include <vtkIntArray.h>

void Cubifier::exportMesh(std::string filename) const {
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(vertices.size());

  // Add vertices.
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    const auto &v = vertices[i] + region.parametricOffset.cast<double>();
    points->SetPoint(i, v.x(), v.y(), v.z());
  }

  // Create unstructured grid.
  vtkNew<vtkUnstructuredGrid> grid;
  grid->SetPoints(points);

  // Create alignment cell data.
  vtkNew<vtkIntArray> alignment;
  alignment->SetName("alignment");
  alignment->SetNumberOfComponents(1);

  vtkNew<vtkIdList> pointIds;

  // Add hexahedral cells.
  for (const auto &hex : hexes) {
    pointIds->Reset();

    for (const auto nodeId : hex) {
      pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
    }

    grid->InsertNextCell(VTK_HEXAHEDRON, pointIds);

    // All hexahedra have alignment -1.
    alignment->InsertNextValue(-1);
  }

  // Add quadrilateral cells.
  for (const auto &quad : quads) {
    pointIds->Reset();

    for (const auto nodeId : quad) {
      pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
    }

    grid->InsertNextCell(VTK_QUAD, pointIds);

    // Determine quad alignment.
    const auto &v0 = vertices[quad[0]];

    int axis = -1;

    bool sameX = true;
    bool sameY = true;
    bool sameZ = true;

    for (const auto nodeId : quad) {
      const auto &v = vertices[nodeId];

      sameX &= (v.x() == v0.x());
      sameY &= (v.y() == v0.y());
      sameZ &= (v.z() == v0.z());
    }

    if (sameX) {
      axis = 0;
    } else if (sameY) {
      axis = 1;
    } else if (sameZ) {
      axis = 2;
    }

    alignment->InsertNextValue(axis);
  }

  // Attach alignment to cell data.
  grid->GetCellData()->AddArray(alignment);

  // Write VTU file.
  vtkNew<vtkXMLUnstructuredGridWriter> writer;
  writer->SetFileName(filename.c_str());
  writer->SetInputData(grid);
  writer->SetDataModeToBinary();

  if (writer->Write() != 1) {
    throw std::runtime_error("Failed to write mesh to " + filename);
  }
}
