#ifndef CUBIFIER_HPP
#define CUBIFIER_HPP

#include "constants.hpp"
#include "ids.hpp"
#include "surface_mesh.hpp"

using Hex = std::array<NodeId, NB_NODE_PER_HEX>;

using ElementMatrix = Eigen::Matrix<double, 8, 8>;

class Cubifier {
private:
  ElementMatrix computeHexaStiffness(const std::array<Vertex, 8> &X);
  void build();

public:
  std::vector<Hex> hexes;
  std::vector<Vertex> vertices;

  std::vector<Voxel> hexToVoxel;

  std::vector<double> hexToDistorsion;
  std::vector<double> hexToScaledJacobian;

  const SurfaceMesh &surfaceMesh;
  const VoxelMesh &mesh;
  const PrimalRegion &region;

  Eigen::Matrix<bool, Eigen::Dynamic, 3> constrained;

  std::vector<Voxel> nodeGridCoordinates;
  std::vector<std::array<NodeId, NB_NODE_PER_QUAD>> quads;

  Cubifier(const SurfaceMesh &surfaceMesh)
      : surfaceMesh(surfaceMesh), mesh(surfaceMesh.region.voxelMesh),
        region(surfaceMesh.region) {
    build();
  }

  void computeHeuristics();
  void exportMesh(std::string filename) const;
  void exportProjection(std::string filename, double discretization) const;
};

#endif
