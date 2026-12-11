#include "primal_region.hpp"
#include "ids.hpp"
#include "voxel_mesh.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <queue>
#include <vector>

void PrimalRegion::reorderDualRegionsToVTK(const VoxelMesh &mesh) {
  constexpr size_t N = NB_NODE_PER_HEX;

  constexpr std::array<std::array<int, DIMENSION>, N> vtkOrder = {{
      {{-1, -1, -1}}, // 0
      {{1, -1, -1}},  // 1
      {{1, 1, -1}},   // 2
      {{-1, 1, -1}},  // 3
      {{-1, -1, 1}},  // 4
      {{1, -1, 1}},   // 5
      {{1, 1, 1}},    // 6
      {{-1, 1, 1}}    // 7
  }};

  const auto oldDualRegions = dualRegions;
  const auto oldCorners = corners;

  std::array<std::array<int, DIMENSION>, N> signs{};
  std::array<DualRegionId, N> reorderedDualRegions{};
  std::array<Voxel, N> reorderedCorners{};

  for (size_t i = 0; i < N; ++i) {
    const auto &region = mesh.regions[oldDualRegions[i]];

    for (size_t axis = 0; axis < DIMENSION; ++axis) {
      const auto &children = region.children[axis];

      const bool isPositive = std::any_of(
          children.begin(), children.end(),
          [&oldDualRegions](const DualRegionInterface &interface) {
            return std::find(oldDualRegions.begin(), oldDualRegions.end(),
                             interface.regionId) != oldDualRegions.end();
          });

      signs[i][axis] = isPositive ? 1 : -1;
    }
  }

  // Verify four positive and four negative regions per axis.
  for (size_t axis = 0; axis < DIMENSION; ++axis) {
    size_t positiveCount = 0;

    for (size_t i = 0; i < N; ++i)
      positiveCount += (signs[i][axis] == 1);

    assert(positiveCount == 4);
  }

  // Reorder both arrays according to VTK node numbering.
  std::array<bool, N> assigned{};

  for (size_t i = 0; i < N; ++i) {
    bool found = false;

    for (size_t vtkId = 0; vtkId < N; ++vtkId) {
      if (signs[i] == vtkOrder[vtkId]) {
        assert(!assigned[vtkId]);

        reorderedDualRegions[vtkId] = oldDualRegions[i];
        reorderedCorners[vtkId] = oldCorners[i];

        assigned[vtkId] = true;
        found = true;
        break;
      }
    }

    assert(found);
  }

  for (bool value : assigned)
    assert(value);

  dualRegions = reorderedDualRegions;
  corners = reorderedCorners;
}

std::array<DualRegionId, NB_NODE_PER_QUAD>
PrimalRegion::getRegionFromFace(Axis a, IntegerSign sign) const {
  const std::array<size_t, NB_NODE_PER_QUAD>
      signedAxisToLocalIds[DIMENSION * 2] = {
          // Axis 0 (X) Sign NEGATIVE
          {0, 3, 7, 4},
          // Axis 0 (X) Sign POSITIVE
          {1, 2, 6, 5},

          // Axis 1 (Y) Sign NEGATIVE
          {0, 1, 5, 4},
          // Axis 1 (Y) Sign POSITIVE
          {3, 2, 6, 7},

          // Axis 2 (Z) Sign NEGATIVE
          {0, 1, 2, 3},
          // Axis 2 (Z) Sign POSITIVE
          {4, 5, 6, 7},
      };
  std::array<DualRegionId, NB_NODE_PER_QUAD> res;
  auto localIds = signedAxisToLocalIds[a * 2 + (sign == POSITIVE ? 1 : 0)];
  for (size_t i = 0; i < NB_NODE_PER_QUAD; i++)
    res[i] = dualRegions[localIds[i]];
  return res;
}

std::array<IntegerSign, DIMENSION>
PrimalRegion::getRegionNormals(DualRegionId dualRegionId) const {
  const std::array<std::array<IntegerSign, DIMENSION>, NB_NODE_PER_HEX>
      normals = {{
          {{NEGATIVE, NEGATIVE, NEGATIVE}},
          {{POSITIVE, NEGATIVE, NEGATIVE}},
          {{POSITIVE, POSITIVE, NEGATIVE}},
          {{NEGATIVE, POSITIVE, NEGATIVE}},
          {{NEGATIVE, NEGATIVE, POSITIVE}},
          {{POSITIVE, NEGATIVE, POSITIVE}},
          {{POSITIVE, POSITIVE, POSITIVE}},
          {{NEGATIVE, POSITIVE, POSITIVE}},
      }};
  size_t i = 0;
  for (DualRegionId rId : dualRegions) {
    if (rId == dualRegionId)
      return normals[i];
    i++;
  }
  throw std::runtime_error("Dual region id not in the regions");
};

// get the square (or box) of adjacent regions. if some adjacent regions are
// missing, sets the resMissingChild flag; otherwise, set it to false
static std::set<DualRegionId> getBox(const VoxelMesh &m, const DualRegionId id,
                                     bool &resMissingChild,
                                     std::set<Axis> excludedAxes = {}) {
  resMissingChild = false;
  std::set<DualRegionId> dualRegionIds;
  std::function<void(const DualRegion &current, std::set<Axis> excludedAxes)>
      addBox = [&](const DualRegion &current, std::set<Axis> excludedAxes) {
        if (resMissingChild)
          return;

        dualRegionIds.insert(current.id);

        for (Axis axis = 0; axis < DIMENSION; axis++) {
          if (excludedAxes.contains(axis))
            continue;

          if (current.children[axis].empty()) {
            resMissingChild = true;
            return;
          }

          assert(current.children[axis].size() == 1);

          const DualRegion &child =
              m.regions[current.children[axis][0].regionId];

          auto childExcludedAxes = excludedAxes;
          childExcludedAxes.insert(axis);

          addBox(child, std::move(childExcludedAxes));

          if (resMissingChild)
            return;
        }
      };
  addBox(m.regions[id], excludedAxes);
  return dualRegionIds;
}

void PrimalRegion::appendVoxel(const Voxel &v) {
  voxels.push_back(v);
  startVoxel = startVoxel.cwiseMin(v);
  endVoxel = endVoxel.cwiseMax(v + Voxel(1, 1, 1));
}

std::vector<PrimalRegion> buildPrimalRegions(const VoxelMesh &m) {
  std::vector<PrimalRegion> primalRegions;

  auto dim = m.bounds();
  auto voxelToPrimalRegionIdsPtr =
      std::make_shared<Eigen::Tensor<VoxelId, DIMENSION>>(dim.x(), dim.y(),
                                                          dim.z());
  Eigen::Tensor<VoxelId, DIMENSION> &voxelToPrimalRegionIds =
      *voxelToPrimalRegionIdsPtr;
  voxelToPrimalRegionIds.setConstant(NO_PRIMAL_REGION);

  for (const DualRegion &region : m.regions) {
    bool missingChild = false;
    std::set<DualRegionId> dualRegionIds = getBox(m, region.id, missingChild);
    if (missingChild)
      continue;
    Voxel parametricOffset = Voxel::Zero();
    for (Axis a = 0; a < DIMENSION; ++a) {
      DualRegionId cur = region.id;
      size_t coord = 0;
      while (!m.regions[cur].children[a].empty()) {
        assert(m.regions[cur].children[a].size() == 1);
        cur = m.regions[cur].children[a][0].regionId;
        coord++;
      }
      parametricOffset[a] = coord;
    }

    assert(dualRegionIds.size() == 8);

    PrimalRegion &primalRegion =
        primalRegions.emplace_back(m, voxelToPrimalRegionIdsPtr);
    primalRegion.id = primalRegions.size() - 1;

    primalRegion.parametricOffset = parametricOffset;

    size_t i = 0;

    for (DualRegionId id : dualRegionIds) {
      primalRegion.dualRegions[i] = id;
      i++;
    }

    primalRegion.reorderDualRegionsToVTK(m);
  }
  std::vector<std::array<DualRegionId, DIMENSION>> dualParents(
      m.regions.size(), {NO_DUAL_REGION, NO_DUAL_REGION, NO_DUAL_REGION});
  for (const DualRegion &region : m.regions) {
    for (Axis a = 0; a < DIMENSION; a++)
      for (const DualRegionInterface &i : region.children[a])
        dualParents[i.regionId][a] = region.id;
  }

  std::vector<Voxel> dualRegionToCorner(m.regions.size());
  std::vector<Voxel> dualRegionToCornerVoxel(m.regions.size());
  for (const DualRegion &dr : m.regions) {
    Voxel toAdd = Voxel::Zero();
    Voxel target = Voxel::Zero();
    Voxel minimum = dr.startSlices;
    Voxel maximum = dr.endSlices;

    for (Axis d = 0; d < DIMENSION; ++d) {
      assert(dr.boundaryNormals[d] != UNDEFINED);
      if (dr.boundaryNormals[d] == ZERO) {
        target[d] = (minimum[d] + maximum[d]) / 2.0;
        continue;
      }

      toAdd[d] = dr.boundaryNormals[d] == POSITIVE ? 1 : 0;
      target[d] = dr.boundaryNormals[d] == POSITIVE ? maximum[d] : minimum[d];
    }
    double minDistance = INFINITY;
    Voxel cornerCandidate;
    Voxel voxelCandidate;
    for (const Voxel &v : dr.voxels) {
      Voxel candidate = v + toAdd;
      bool valid = true;
      for (Axis a = 0; a < DIMENSION; a++) {
        if (dualParents[dr.id][a] == NO_DUAL_REGION || dr.children[a].empty())
          continue;
        Voxel neighbour = v;
        neighbour[a]--;

        bool inBounds = (neighbour.array() > 0).all();
        inBounds |= (neighbour.array() < m.bounds().array()).all();
        assert(inBounds);
        if (m.getId(neighbour) == NO_VOXEL) {
          valid = false;
          break;
        }
      }
      if (!valid)
        continue;
      double dist = (candidate.cast<double>() - target.cast<double>()).norm();
      if (dist >= minDistance)
        continue;
      minDistance = dist;
      cornerCandidate = candidate;
      voxelCandidate = v;
    }
    assert(minDistance != INFINITY);
    dualRegionToCorner[dr.id] = cornerCandidate;
    dualRegionToCornerVoxel[dr.id] = voxelCandidate;
  }

  std::queue<Voxel> floodingVoxels;
  for (PrimalRegion &pr : primalRegions) {
    for (DualRegionId drId : pr.dualRegions) {
      const DualRegion &dr = m.regions[drId];
      std::array<IntegerSign, DIMENSION> normals = pr.getRegionNormals(drId);
      Voxel minimum = dr.startSlices;
      Voxel maximum = dr.endSlices;
      Voxel cornerVoxel = dualRegionToCornerVoxel[dr.id];
      for (Axis a = 0; a < DIMENSION; a++) {
        if (normals[a] == POSITIVE && dualParents[drId][a] != NO_DUAL_REGION)
          maximum[a] = cornerVoxel[a];
        if (normals[a] == NEGATIVE && !dr.children[a].empty())
          minimum[a] = cornerVoxel[a];
      }
      for (const Voxel &v : dr.voxels) {
        if ((v.array() < minimum.array()).any())
          continue;
        if ((v.array() >= maximum.array()).any())
          continue;
        pr.appendVoxel(v);
        voxelToPrimalRegionIds(v.x(), v.y(), v.z()) = pr.id;
        floodingVoxels.push(v);
      }
    }
  }

  while (!floodingVoxels.empty()) {
    const Voxel v = floodingVoxels.front();
    floodingVoxels.pop();
    const PrimalRegionId prId = voxelToPrimalRegionIds(v.x(), v.y(), v.z());
    for (const Voxel &neighbor : m.getCrossNeighbours(v)) {
      VoxelId &neighborRegionId =
          voxelToPrimalRegionIds(neighbor.x(), neighbor.y(), neighbor.z());
      if (neighborRegionId != NO_PRIMAL_REGION)
        continue;
      neighborRegionId = prId;
      primalRegions[prId].appendVoxel(neighbor);
      voxelToPrimalRegionIds(v.x(), v.y(), v.z()) = prId;
      floodingVoxels.push(neighbor);
    }
  }

  for (PrimalRegion &pr : primalRegions)
    for (size_t i = 0; i < pr.dualRegions.size(); i++)
      pr.corners[i] = dualRegionToCorner[pr.dualRegions[i]];

  return primalRegions;
}
