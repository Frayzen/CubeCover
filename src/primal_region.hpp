#ifndef PRIMAL_REGION_HPP
#define PRIMAL_REGION_HPP
#include "constants.hpp"
#include "ids.hpp"
#include "signed_axis.hpp"
#include <array>
#include <memory>
#include <unsupported/Eigen/CXX11/Tensor>

class VoxelMesh;
struct PrimalRegion {
  const VoxelMesh &voxelMesh;
  const std::shared_ptr<Eigen::Tensor<VoxelId, DIMENSION>> voxelToPrimalRegion;
  PrimalRegion(const VoxelMesh &voxelMesh,
               const std::shared_ptr<Eigen::Tensor<VoxelId, DIMENSION>>
                   voxelToPrimalRegion)
      : voxelMesh(voxelMesh), voxelToPrimalRegion(voxelToPrimalRegion) {};

  size_t id;
  std::vector<Voxel> voxels;

  void appendVoxel(const Voxel &v);

  std::array<std::tuple<size_t, size_t, Axis>, NB_EDGE_PER_HEX>
      dualRegionAdjacencies = {{
          // BOTTOM CROWN
          {0, 1, 0},
          {1, 2, 1},
          {2, 3, 0},
          {3, 0, 1},
          // TOP CROWN
          {4, 5, 0},
          {5, 6, 1},
          {6, 7, 0},
          {7, 4, 1},
          // VERTICAL LINKS
          {0, 4, 2},
          {1, 5, 2},
          {2, 6, 2},
          {3, 7, 2},
      }};

  Voxel parametricOffset = Voxel::Zero();
  Voxel startVoxel = Voxel(MAX_SLICE, MAX_SLICE, MAX_SLICE);
  Voxel endVoxel = Voxel(0, 0, 0);
  /* VTK-LIKE ORDERING
  // 0	-	-	-
  // 1	+	-	-
  // 2	+	+	-
  // 3	-	+	-
  // 4	-	-	+
  // 5	+	-	+
  // 6	+	+	+
  // 7	-	+	+
   */
  std::array<Voxel, NB_NODE_PER_HEX> corners;
  std::array<DualRegionId, NB_NODE_PER_HEX> dualRegions;

  std::array<IntegerSign, DIMENSION>
  getRegionNormals(DualRegionId dualRegionId) const;
  std::array<DualRegionId, NB_NODE_PER_QUAD>
  getRegionFromFace(Axis a, IntegerSign sign) const;
  void reorderDualRegionsToVTK(const VoxelMesh &mesh);
};

std::vector<PrimalRegion> buildPrimalRegions(const VoxelMesh &mesh);

#endif
