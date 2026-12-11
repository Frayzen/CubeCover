#include "cubifier.hpp"
#include <array>
#include <cassert>
#include <vector>

#include "shape_functions.hpp"
#include <string>

#include <Eigen/LU>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkHexahedron.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

void Cubifier::computeHeuristics() {
  hexToDistorsion.clear();
  hexToScaledJacobian.clear();

  hexToDistorsion.reserve(hexes.size());
  hexToScaledJacobian.reserve(hexes.size());

  // Add hexahedral cells.
  for (const auto &hex : hexes) {
    std::array<Vertex, 8> hexNodes;
    size_t localNodeId = 0;
    for (const auto nodeId : hex)
      hexNodes[localNodeId++] = vertices[nodeId];

    double minDistorsion = INFINITY;
    Eigen::Matrix3d jacobian;
    for (Voxel evaluateNode : signedHexOffsets) {
      jacobian = computeHexaJacobian(hexNodes,
                                     evaluateNode.cast<double>() * gaussValue);
      double scaledJacobian = jacobian.determinant();
      minDistorsion = std::min(minDistorsion, jacobian.determinant());
    }
    hexToDistorsion.push_back(minDistorsion);

    double minScaledJacobian;
    jacobian = computeHexaJacobian(hexNodes);
    minScaledJacobian = jacobian.determinant();
    for (size_t col = 0; col < 3; col++)
      minScaledJacobian /= jacobian.col(col).norm();
    for (Voxel evaluateNode : signedHexOffsets) {
      jacobian = computeHexaJacobian(hexNodes, evaluateNode.cast<double>());
      double scaledJacobian = jacobian.determinant();
      for (size_t col = 0; col < 3; col++)
        scaledJacobian /= jacobian.col(col).norm();
      minScaledJacobian = std::min(minScaledJacobian, scaledJacobian);
    }

    hexToScaledJacobian.push_back(minScaledJacobian);
  }
}

void Cubifier::exportProjection(std::string filename,
                                double discretization) const {
  if (!std::isfinite(discretization) || discretization <= 0.0) {
    throw std::invalid_argument("Discretization must be finite and positive.");
  }

  if (filename.empty()) {
    throw std::invalid_argument("Output filename cannot be empty.");
  }

  if (hexes.empty()) {
    throw std::runtime_error("Cannot export an empty hexahedral mesh.");
  }

  if (hexToVoxel.size() != hexes.size()) {
    throw std::runtime_error("hexToVoxel and hexes must have the same size.");
  }

  constexpr double tolerance = 1e-9;
  constexpr int maxIterations = 50;
  constexpr int maxBacktracking = 12;
  constexpr std::size_t maxGridPoints = 100000000;

  const Eigen::Vector3d offset = region.parametricOffset.cast<double>();

  const Eigen::Vector3d domainMin = offset;
  const Eigen::Vector3d domainMax = offset + Eigen::Vector3d::Ones();

  // VTK hexahedron node ordering.
  const int signs[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
                           {-1, -1, 1},  {1, -1, 1},  {1, 1, 1},  {-1, 1, 1}};

  // Generate sampling coordinates.
  std::array<std::vector<double>, 3> coordinates;

  for (int axis = 0; axis < 3; ++axis) {
    const double intervalCount = 1.0 / discretization;

    if (!std::isfinite(intervalCount) ||
        intervalCount > static_cast<double>(maxGridPoints)) {
      throw std::runtime_error("Discretization produces too many grid points.");
    }

    for (std::size_t i = 0;; ++i) {
      const double x =
          domainMin[axis] + static_cast<double>(i) * discretization;

      if (x >= domainMax[axis] - tolerance) {
        if (coordinates[axis].empty() ||
            coordinates[axis].back() < domainMax[axis]) {
          coordinates[axis].push_back(domainMax[axis]);
        } else {
          coordinates[axis].back() = domainMax[axis];
        }
        break;
      }

      coordinates[axis].push_back(x);
    }
  }

  const vtkIdType nx = static_cast<vtkIdType>(coordinates[0].size());
  const vtkIdType ny = static_cast<vtkIdType>(coordinates[1].size());
  const vtkIdType nz = static_cast<vtkIdType>(coordinates[2].size());

  if (nx < 2 || ny < 2 || nz < 2) {
    throw std::runtime_error(
        "The sampling grid must contain at least two points "
        "along each axis.");
  }

  const std::size_t numberOfPoints = static_cast<std::size_t>(nx) *
                                     static_cast<std::size_t>(ny) *
                                     static_cast<std::size_t>(nz);

  if (numberOfPoints > maxGridPoints) {
    throw std::runtime_error(
        "Generated grid exceeds the maximum allowed size.");
  }

  // Evaluate trilinear mapping and Jacobian.
  auto evaluateHex = [&](const std::array<Vertex, 8> &nodes,
                         const Eigen::Vector3d &uvw, Eigen::Vector3d &position,
                         Eigen::Matrix3d &J) {
    const double xi = uvw.x();
    const double eta = uvw.y();
    const double zeta = uvw.z();

    position.setZero();
    J.setZero();

    for (int i = 0; i < 8; ++i) {
      const double a = signs[i][0];
      const double b = signs[i][1];
      const double c = signs[i][2];

      const double fx = a > 0 ? xi : 1.0 - xi;
      const double fy = b > 0 ? eta : 1.0 - eta;
      const double fz = c > 0 ? zeta : 1.0 - zeta;

      const double N = fx * fy * fz;

      const double dN_dxi = a * fy * fz;
      const double dN_deta = b * fx * fz;
      const double dN_dzeta = c * fx * fy;

      const Eigen::Vector3d gradient(dN_dxi, dN_deta, dN_dzeta);

      position += N * nodes[i];
      J += nodes[i] * gradient.transpose();
    }
  };

  // Invert trilinear mapping using damped Newton iteration.
  auto invertHex = [&](const std::array<Vertex, 8> &nodes,
                       const Eigen::Vector3d &point,
                       Eigen::Vector3d &uvw) -> bool {
    uvw = Eigen::Vector3d(0.5, 0.5, 0.5);

    for (int iteration = 0; iteration < maxIterations; ++iteration) {

      Eigen::Vector3d position;
      Eigen::Matrix3d J;

      evaluateHex(nodes, uvw, position, J);

      const Eigen::Vector3d residual = position - point;
      const double error = residual.norm();

      if (!std::isfinite(error)) {
        return false;
      }

      if (error < tolerance) {
        break;
      }

      Eigen::FullPivLU<Eigen::Matrix3d> lu(J);

      if (!lu.isInvertible()) {
        return false;
      }

      const Eigen::Vector3d delta = lu.solve(residual);

      if (!delta.allFinite()) {
        return false;
      }

      // Backtracking line search.
      bool accepted = false;
      double alpha = 1.0;

      for (int step = 0; step < maxBacktracking; ++step) {

        const Eigen::Vector3d candidate = uvw - alpha * delta;

        Eigen::Vector3d candidatePosition;
        Eigen::Matrix3d candidateJ;

        evaluateHex(nodes, candidate, candidatePosition, candidateJ);

        const double candidateError = (candidatePosition - point).norm();

        if (std::isfinite(candidateError) && candidateError < error) {

          uvw = candidate;
          accepted = true;
          break;
        }

        alpha *= 0.5;
      }

      if (!accepted) {
        return false;
      }
    }

    Eigen::Vector3d position;
    Eigen::Matrix3d J;

    evaluateHex(nodes, uvw, position, J);

    if ((position - point).norm() > tolerance) {
      return false;
    }

    return (uvw.array() >= -tolerance).all() &&
           (uvw.array() <= 1.0 + tolerance).all();
  };

  // Precompute hexahedra and bounding boxes.
  struct HexData {
    std::array<Vertex, 8> nodes;
    Eigen::Vector3d min;
    Eigen::Vector3d max;
  };

  std::vector<HexData> hexData;
  hexData.reserve(hexes.size());

  for (const auto &hex : hexes) {
    HexData data;

    data.min.setConstant(std::numeric_limits<double>::max());

    data.max.setConstant(std::numeric_limits<double>::lowest());

    for (int i = 0; i < 8; ++i) {
      if (hex[i] < 0 || static_cast<std::size_t>(hex[i]) >= vertices.size()) {
        throw std::runtime_error(
            "Hexahedron contains an invalid vertex index.");
      }

      data.nodes[i] = vertices[hex[i]].cast<double>() + offset;

      data.min = data.min.cwiseMin(data.nodes[i]);

      data.max = data.max.cwiseMax(data.nodes[i]);
    }

    hexData.push_back(data);
  }

  // Create projected points.
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();

  const vtkIdType totalPoints = static_cast<vtkIdType>(numberOfPoints);

  points->SetNumberOfPoints(totalPoints);

  auto pointId = [nx, ny](vtkIdType i, vtkIdType j, vtkIdType k) {
    return i + nx * (j + ny * k);
  };

  // Project Cartesian grid points.
  for (vtkIdType k = 0; k < nz; ++k) {
    for (vtkIdType j = 0; j < ny; ++j) {
      for (vtkIdType i = 0; i < nx; ++i) {

        const Eigen::Vector3d p(coordinates[0][i], coordinates[1][j],
                                coordinates[2][k]);

        bool found = false;
        Eigen::Vector3d projected;

        for (std::size_t h = 0; h < hexData.size(); ++h) {

          const auto &data = hexData[h];

          // Bounding-box rejection.
          if ((p.array() < data.min.array() - tolerance).any() ||
              (p.array() > data.max.array() + tolerance).any()) {
            continue;
          }

          Eigen::Vector3d uvw;

          if (!invertHex(data.nodes, p, uvw)) {
            continue;
          }

          uvw = uvw.cwiseMax(0.0).cwiseMin(1.0);

          // Map into voxel coordinates.
          projected = hexToVoxel[h].cast<double>() + uvw;

          found = true;
          break;
        }

        if (!found) {
          throw std::runtime_error(
              "Could not find a hexahedron containing point (" +
              std::to_string(p.x()) + ", " + std::to_string(p.y()) + ", " +
              std::to_string(p.z()) + ").");
        }

        points->SetPoint(pointId(i, j, k), projected.x(), projected.y(),
                         projected.z());
      }
    }
  }

  // Construct Cartesian hexahedral connectivity.
  vtkNew<vtkUnstructuredGrid> grid;
  grid->SetPoints(points);

  for (vtkIdType k = 0; k < nz - 1; ++k) {
    for (vtkIdType j = 0; j < ny - 1; ++j) {
      for (vtkIdType i = 0; i < nx - 1; ++i) {

        vtkIdType ids[8] = {pointId(i, j, k),
                            pointId(i + 1, j, k),
                            pointId(i + 1, j + 1, k),
                            pointId(i, j + 1, k),
                            pointId(i, j, k + 1),
                            pointId(i + 1, j, k + 1),
                            pointId(i + 1, j + 1, k + 1),
                            pointId(i, j + 1, k + 1)};

        grid->InsertNextCell(VTK_HEXAHEDRON, 8, ids);
      }
    }
  }

  // Export VTU.
  vtkNew<vtkXMLUnstructuredGridWriter> writer;

  writer->SetFileName(filename.c_str());
  writer->SetInputData(grid);
  writer->SetDataModeToBinary();

  if (writer->Write() != 1) {
    throw std::runtime_error("Failed to write projection to " + filename);
  }
}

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

  bool computedHeuristics = !hexToScaledJacobian.empty();
  vtkNew<vtkDoubleArray> scaledJacobians;
  vtkNew<vtkDoubleArray> distorsions;
  if (computedHeuristics) {
    scaledJacobians->SetName("scaledJacobians");
    scaledJacobians->SetNumberOfComponents(1);

    distorsions->SetName("distorsions");
    distorsions->SetNumberOfComponents(1);
  }

  vtkNew<vtkIdList> pointIds;

  // Add hexahedral cells.
  size_t hexId = 0;
  for (const auto &hex : hexes) {
    pointIds->Reset();
    std::array<Vertex, 8> hexNodes;
    size_t localNodeId = 0;
    for (const auto nodeId : hex) {
      pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
      hexNodes[localNodeId++] = vertices[nodeId];
    }
    grid->InsertNextCell(VTK_HEXAHEDRON, pointIds);
    if (computedHeuristics) {
      distorsions->InsertNextValue(hexToDistorsion[hexId]);
      scaledJacobians->InsertNextValue(hexToScaledJacobian[hexId]);
    }
    alignment->InsertNextValue(-1);
    hexId++;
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
    if (computedHeuristics) {

      scaledJacobians->InsertNextValue(-1);
      distorsions->InsertNextValue(-1);
    }
  }

  // Attach alignment to cell data.
  grid->GetCellData()->AddArray(alignment);
  if (computedHeuristics) {
    grid->GetCellData()->AddArray(scaledJacobians);
    grid->GetCellData()->AddArray(distorsions);
  }

  // Write VTU file.
  vtkNew<vtkXMLUnstructuredGridWriter> writer;
  writer->SetFileName(filename.c_str());
  writer->SetInputData(grid);
  writer->SetDataModeToBinary();

  if (writer->Write() != 1) {
    throw std::runtime_error("Failed to write mesh to " + filename);
  }
}
