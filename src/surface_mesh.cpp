#include "surface_mesh.hpp"
#include "ids.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <functional>
#include <queue>
#include <utility>
#include <vector>

SurfaceMesh::SurfaceMesh(const PrimalRegion &region) : region(region) {
  generateSurface();
  buildPrimalRegions();
}

// ============================================================
// Find region corner
// ============================================================

NodeId SurfaceMesh::findCorner(Voxel target) const {

  double minDist = std::numeric_limits<double>::max();
  NodeId minVertex = NO_NODE;

  for (QuadId quadId = 0; quadId < quads.size(); quadId++) {
    for (EdgeId edgeId : quadToEdges[quadId]) {
      for (NodeId vertexId : edges[edgeId]) {
        const Voxel &v = nodes[vertexId];
        const double dist = (v - target).norm();
        if (dist < minDist) {
          minDist = dist;
          minVertex = vertexId;
        }
      }
    }
  }
  assert(minVertex != NO_NODE);
  return minVertex;
}

// ============================================================
// Find all region corners
// ============================================================

std::vector<NodeId> SurfaceMesh::findCorners() const {
  std::vector<NodeId> res;
  for (DualRegionId drId : region.dualRegions) {
    std::array<IntegerSign, DIMENSION> normals = region.getRegionNormals(drId);
    Voxel target;
    for (Axis a = 0; a < DIMENSION; a++)
      if (normals[a] == NEGATIVE)
        target[a] = region.startVoxel[a];
      else
        target[a] = region.endVoxel[a];
    res.push_back(findCorner(target));
  }
  return res;
}

std::vector<NodeId> SurfaceMesh::getNeighbours(NodeId vertexId) const {

  std::vector<NodeId> res;

  for (EdgeId eId = 0; eId < edges.size(); ++eId) {
    const auto &edge = edges[eId];

    if (edge[0] == vertexId)
      res.push_back(edge[1]);
    else if (edge[1] == vertexId)
      res.push_back(edge[0]);
  }

  return res;
}

// ============================================================
// Dijkstra shortest path
// ============================================================

std::vector<EdgeId> SurfaceMesh::findShortestPath(NodeId start,
                                                  NodeId goal) const {

  using QueueItem = std::pair<double, NodeId>;

  const double INF = std::numeric_limits<double>::max();

  std::vector<double> dist(nodes.size(), INF);

  std::vector<NodeId> previous(nodes.size(), NO_NODE);

  std::vector<EdgeId> previousEdge(nodes.size(), NO_EDGE);

  std::priority_queue<QueueItem, std::vector<QueueItem>,
                      std::greater<QueueItem>>
      queue;

  dist[start] = 0.0;

  queue.emplace(0.0, start);

  while (!queue.empty()) {

    const auto [currentDist, current] = queue.top();

    queue.pop();

    if (currentDist > dist[current])
      continue;

    if (current == goal)
      break;

    for (EdgeId eId : vertexToEdges[current]) {

      const Edge &edge = edges[eId];

      const NodeId neighbor = edge[0] == current ? edge[1] : edge[0];

      assert(current != neighbor);
      Voxel edgeDirection = nodes[current] - nodes[neighbor];
      double weight = edgeDirection.norm();

      std::array<bool, DIMENSION> foundAxis = {false, false, false};
      size_t amountDifferentAxis = 0;
      Axis dirAxis = NO_AXIS;
      for (Axis a = 0; a < DIMENSION; a++)
        if (std::abs(edgeDirection[a]) > region.voxelMesh.voxelSize / 2)
          dirAxis = a;
      assert(dirAxis != NO_AXIS);
      for (QuadId qId : edgeToQuads[eId]) {
        Axis a = quadToNormal[qId];
        if (!foundAxis[a])
          amountDifferentAxis++;
        foundAxis[a] = true;
      }

      // Done in order to prefer sharp edges rather than planar surfaces
      if (amountDifferentAxis == 1)
        weight *= (1 + weight / 100.0);

      const double candidate = currentDist + weight;

      if (candidate < dist[neighbor]) {

        dist[neighbor] = candidate;

        previous[neighbor] = current;
        previousEdge[neighbor] = eId;

        queue.emplace(candidate, neighbor);
      }
    }
  }

  if (start != goal && previous[goal] == NO_NODE)
    return {};

  std::vector<EdgeId> path;

  for (NodeId current = goal; current != start; current = previous[current]) {

    if (previousEdge[current] == NO_EDGE)
      return {};

    path.push_back(previousEdge[current]);
  }

  std::reverse(path.begin(), path.end());

  return path;
}

// ============================================================
// Find paths between region corners
// ============================================================

std::vector<SurfacePath> SurfaceMesh::findPaths() {

  regionCorners = findCorners();

  paths.clear();

  for (auto [firstDualLocalId, secondDualLocalId, axis] :
       region.dualRegionAdjacencies) {
    const DualRegionId &firstDrId = region.dualRegions[firstDualLocalId];
    const DualRegionId &secondDrId = region.dualRegions[secondDualLocalId];

    SurfacePath path;
    path.regions[0] = firstDrId;
    path.regions[1] = secondDrId;
    path.normal = axis;
    path.edges = findShortestPath(regionCorners[firstDualLocalId],
                                  regionCorners[secondDualLocalId]);
    const PathId pathId = paths.size();

    for (EdgeId eId : path.edges)
      edgeToPaths[eId].push_back(pathId);

    paths.push_back(std::move(path));
  }
  return paths;
}

void SurfaceMesh::buildPrimalRegions() {
  findPaths();

  if (quadToEdges.size() != quads.size())
    throw std::runtime_error("SurfaceMesh: quadToEdges size mismatch.");

  if (quadToRegion.size() != quads.size())
    throw std::runtime_error("SurfaceMesh: quadToRegion size mismatch.");

  if (edgeToQuads.size() != edges.size())
    throw std::runtime_error("SurfaceMesh: edgeToQuads size mismatch.");

  if (edgeToPaths.size() != edges.size())
    throw std::runtime_error("SurfaceMesh: edgeToPaths size mismatch.");

  // ==========================================================
  // 1. FLOOD FILL SURFACES
  // ==========================================================

  std::vector<bool> visited(quads.size(), false);

  for (QuadId seed = 0; seed < quads.size(); ++seed) {

    if (visited[seed])
      continue;

    std::array<size_t, DIMENSION> encounteredAxis{};
    std::set<DualRegionId> encounteredRegions;

    std::vector<QuadId> surfaceQuads;
    std::queue<QuadId> queue;

    visited[seed] = true;
    queue.push(seed);

    DualRegionId seedRegionId = quadToRegion[seed];

    while (!queue.empty()) {

      const QuadId qId = queue.front();
      queue.pop();

      surfaceQuads.push_back(qId);
      encounteredRegions.insert(quadToRegion[qId]);

      for (EdgeId eId : quadToEdges[qId]) {

        if (eId >= edges.size())
          throw std::runtime_error("SurfaceMesh: invalid quad edge index.");

        // Path edge: record its normal and do not cross.
        if (!edgeToPaths[eId].empty()) {
          for (PathId pId : edgeToPaths[eId]) {

            if (pId >= paths.size())
              throw std::runtime_error("SurfaceMesh: invalid path index.");

            if (paths[pId].regions[0] != seedRegionId &&
                paths[pId].regions[1] != seedRegionId)
              continue;
            const Axis a = paths[pId].normal;
            const size_t axis = static_cast<size_t>(a);

            if (axis >= DIMENSION)
              throw std::runtime_error("SurfaceMesh: invalid path normal.");

            encounteredAxis[axis]++;
          }

          continue;
        }

        // Non-path edge: visit adjacent quads.
        for (QuadId neighbor : edgeToQuads[eId]) {
          if (neighbor >= quads.size())
            throw std::runtime_error(
                "SurfaceMesh: invalid adjacent quad index.");

          if (visited[neighbor])
            continue;

          visited[neighbor] = true;
          queue.push(neighbor);
        }
      }
    }

    assert(encounteredRegions.size() == 4);

    // Determine the missing axis.
    Axis missingAxis = NO_AXIS;
    size_t minimumCounts = std::numeric_limits<size_t>::max();

    for (Axis a = 0; a < DIMENSION; ++a) {
      if (encounteredAxis[a] >= minimumCounts)
        continue;

      minimumCounts = encounteredAxis[a];
      missingAxis = a;
    }

    // Determine the average normal sign.
    int normalSignSum = 0;

    for (QuadId qId : surfaceQuads) {
      if (quadToNormal[qId] == missingAxis)
        normalSignSum += quadToNormalSign[qId] == POSITIVE ? 1 : -1;
    }

    IntegerSign averageSign = normalSignSum < 0 ? NEGATIVE : POSITIVE;

    surfaces.push_back({
        .quads = std::move(surfaceQuads),
        .normal = missingAxis,
        .sign = averageSign,
        .regions = std::move(encounteredRegions),
        .isInternal = false,
    });
  }
}
