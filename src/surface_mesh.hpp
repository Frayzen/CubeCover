#ifndef SURFACE_MESH_HPP
#define SURFACE_MESH_HPP
#include "ids.hpp"
#include "primal_region.hpp"
#include "signed_axis.hpp"
#include <map>
#include <set>
#include <vector>

using GridVertex = std::array<SliceId, 3>;
using EdgeKey = std::array<NodeId, 2>;

struct SurfacePath {
  std::vector<EdgeId> edges;
  Axis normal;
  DualRegionId regions[2];
};

using Edge = std::array<NodeId, 2>;
using Quad = std::array<NodeId, 4>;
using QuadEdges = std::array<EdgeId, 4>;

struct Surface {
  std::vector<QuadId> quads;
  Axis normal;
  IntegerSign sign;
  std::set<DualRegionId> regions;

  bool allRegionsInSet(const std::set<DualRegionId> &dualRegionIds) const {
    for (DualRegionId id : regions) {
      if (!dualRegionIds.contains(id))
        return false;
    }
    return true;
  }
};

struct SurfaceMesh {
private:
  NodeId getVertexId(const GridVertex p);

  EdgeId getEdgeId(NodeId a, NodeId b);

  QuadId addQuad(const std::array<GridVertex, 4> &corners, Axis normal,
                 IntegerSign normalSign, DualRegionId regionId);
  QuadId addQuad(Voxel v, Axis normal, IntegerSign normalSign);

  std::map<EdgeKey, EdgeId> edgeToId;
  std::map<GridVertex, NodeId> vertexToId;
  void buildPrimalRegions();
  void generateSurface();

public:
  const PrimalRegion &region;

  std::vector<Voxel> nodes;
  std::vector<Edge> edges;
  std::vector<Quad> quads;

  // Quad connectivity
  std::vector<QuadEdges> quadToEdges;
  std::vector<DualRegionId> quadToRegion;
  std::vector<Axis> quadToNormal;
  std::vector<IntegerSign> quadToNormalSign;

  std::vector<Surface> surfaces;

  // Edge connectivity
  std::vector<std::vector<QuadId>> edgeToQuads;

  // Vertex connectivity
  std::vector<std::vector<EdgeId>> vertexToEdges;

  // Region corners
  std::array<NodeId, NB_NODE_PER_HEX> regionCorners = {NO_NODE, NO_NODE,
                                                       NO_NODE, NO_NODE};

  // Paths between region corners
  std::vector<SurfacePath> paths;

  // For each edge, the paths using it.
  std::vector<std::vector<PathId>> edgeToPaths;

  SurfaceMesh(const PrimalRegion &region);

  NodeId findCorner(Voxel target) const;

  std::vector<NodeId> findCorners() const;

  std::vector<NodeId> getNeighbours(NodeId vertexId) const;

  std::vector<EdgeId> findShortestPath(NodeId start, NodeId goal,
                                       bool isInternal) const;

  std::vector<SurfacePath> findPaths();

  void exportMesh(std::string filename) const;
};

#endif
