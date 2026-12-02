#include "primal_region.hpp"
#include "ids.hpp"
#include "voxel_mesh.hpp"

#include <algorithm>
#include <array>
#include <cassert>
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

Voxel PrimalRegion::getRegionNormals(DualRegionId dualRegionId) const {
  const std::array<Voxel, NB_NODE_PER_HEX> normals = {
      Voxel(-1, -1, -1), Voxel(+1, -1, -1), Voxel(+1, +1, -1),
      Voxel(-1, +1, -1), Voxel(-1, -1, +1), Voxel(+1, -1, +1),
      Voxel(+1, +1, +1), Voxel(-1, +1, +1),
  };
  size_t i = 0;
  for (DualRegionId rId : dualRegions) {
    if (rId == dualRegionId)
      return normals[i];
    i++;
  }
  throw std::runtime_error("Dual region id not in the regions");
};

SurfaceId PrimalRegion::getSurfaceFromPosition(const Vertex &v) {
  struct Face {
    int axis;
    IntegerSign sign;
    int corners[4];
  };

  static constexpr Face faces[] = {
      // X-
      {0, NEGATIVE, {0, 3, 7, 4}},

      // X+
      {0, POSITIVE, {1, 2, 6, 5}},

      // Y-
      {1, NEGATIVE, {0, 1, 5, 4}},

      // Y+
      {1, POSITIVE, {3, 2, 6, 7}},

      // Z-
      {2, NEGATIVE, {0, 1, 2, 3}},

      // Z+
      {2, POSITIVE, {4, 5, 6, 7}},
  };

  double minDistanceSquared = std::numeric_limits<double>::max();
  SurfaceId closestSurface = NO_SURFACE;

  const auto pointTriangleDistanceSquared = [](const Vertex &p, const Vertex &a,
                                               const Vertex &b,
                                               const Vertex &c) -> double {
    const auto ab = b - a;
    const auto ac = c - a;
    const auto ap = p - a;

    const double d1 = ab.dot(ap);
    const double d2 = ac.dot(ap);

    if (d1 <= 0.0 && d2 <= 0.0)
      return (p - a).squaredNorm();

    const auto bp = p - b;
    const double d3 = ab.dot(bp);
    const double d4 = ac.dot(bp);

    if (d3 >= 0.0 && d4 <= d3)
      return (p - b).squaredNorm();

    const double vc = d1 * d4 - d3 * d2;

    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
      const double v = d1 / (d1 - d3);
      const auto q = a + v * ab;
      return (p - q).squaredNorm();
    }

    const auto cp = p - c;
    const double d5 = ab.dot(cp);
    const double d6 = ac.dot(cp);

    if (d6 >= 0.0 && d5 <= d6)
      return (p - c).squaredNorm();

    const double vb = d5 * d2 - d1 * d6;

    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
      const double w = d2 / (d2 - d6);
      const auto q = a + w * ac;
      return (p - q).squaredNorm();
    }

    const double va = d3 * d6 - d5 * d4;

    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
      const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
      const auto q = b + w * (c - b);
      return (p - q).squaredNorm();
    }

    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom;
    const double w = vc * denom;

    const auto q = a + ab * v + ac * w;

    return (p - q).squaredNorm();
  };

  for (const auto &face : faces) {
    const auto &c = face.corners;

    const Vertex a = corners[c[0]].cast<double>();
    const Vertex b = corners[c[1]].cast<double>();
    const Vertex cc = corners[c[2]].cast<double>();
    const Vertex d = corners[c[3]].cast<double>();

    // Split quadrilateral into two triangles.
    const double distance1 = pointTriangleDistanceSquared(v, a, b, cc);

    const double distance2 = pointTriangleDistanceSquared(v, a, cc, d);

    const double distanceSquared = std::min(distance1, distance2);

    if (distanceSquared < minDistanceSquared) {
      minDistanceSquared = distanceSquared;
      closestSurface = getSurfaceId(static_cast<Axis>(face.axis), face.sign);
    }
  }

  return closestSurface;
}
