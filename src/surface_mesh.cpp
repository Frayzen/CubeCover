#include "surface_mesh.hpp"
#include "ids.hpp"
#include "voxel_mesh.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <functional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

SurfaceMesh::SurfaceMesh(const VoxelMesh &mesh)
    : m(mesh), regionToQuadIds(m.regions.size()) {}

// ============================================================
// Find region corner
// ============================================================

NodeId SurfaceMesh::findCorner(DualRegionId regionId) const {

  const DualRegion &r = m.regions[regionId];

  Vertex target = Vertex::Zero();

  int numNormals = 0;

  for (Axis d = 0; d < DIMENSION; ++d) {

    assert(r.boundaryNormals[d] != UNDEFINED);

    if (r.boundaryNormals[d] == ZERO) {

      target[d] = (r.startSlices[d] + r.endSlices[d]) / 2.0;

      continue;
    }

    ++numNormals;

    target[d] =
        r.boundaryNormals[d] == POSITIVE ? r.endSlices[d] : r.startSlices[d];
  }
  target *= m.voxelSize;

  assert(numNormals > 0);

  double minDist = std::numeric_limits<double>::max();
  NodeId minVertex = NO_NODE;

  assert(!regionToQuadIds[regionId].empty());

  for (QuadId quadId : regionToQuadIds[regionId]) {
    for (EdgeId edgeId : quadToEdges[quadId]) {
      for (NodeId vertexId : edges[edgeId]) {
        const Vertex &v = nodes[vertexId].cast<double>() * m.voxelSize;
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

  res.reserve(m.regions.size());

  for (DualRegionId rId = 0; rId < m.regions.size(); ++rId)
    res.push_back(findCorner(rId));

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
        if (std::abs(edgeDirection[a]) > m.voxelSize / 2)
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

  for (DualRegionId rId = 0; rId < m.regions.size(); ++rId) {

    const DualRegion &r = m.regions[rId];

    for (Axis a = 0; a < DIMENSION; ++a) {

      for (const DualRegionInterface &interface : r.children[a]) {

        const DualRegionId adjId = interface.regionId;
        const DualRegion &adj = m.regions[adjId];

        SurfacePath path;
        path.regions[0] = rId;
        path.regions[1] = adjId;

        path.normal = interface.normal;

        path.edges = findShortestPath(regionCorners[rId], regionCorners[adjId]);

        const PathId pathId = paths.size();

        for (EdgeId eId : path.edges)
          edgeToPaths[eId].push_back(pathId);

        paths.push_back(std::move(path));
      }
    }
  }

  return paths;
}

// get the square (or box) of adjacent regions. if some adjacent regions are
// missing, sets the resMissingChild flag; otherwise, set it to false
std::set<DualRegionId> SurfaceMesh::getBox(const DualRegionId id,
                                           bool &resMissingChild,
                                           std::set<Axis> excludedAxes) const {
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

std::vector<PrimalRegion> SurfaceMesh::buildPrimalRegions() {
  findPaths();

  if (quadToEdges.size() != quads.size())
    throw std::runtime_error("SurfaceMesh: quadToEdges size mismatch.");

  if (edgeToQuads.size() != edges.size())
    throw std::runtime_error("SurfaceMesh: edgeToQuads size mismatch.");

  if (edgeToPaths.size() != edges.size())
    throw std::runtime_error("SurfaceMesh: edgeToPaths size mismatch.");

  // ==========================================================
  // 1. FLOOD FILL SURFACES
  // ==========================================================

  std::vector<bool> visited(quads.size(), false);

  surfaces.clear();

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

      encounteredRegions.insert(quadToRegion[qId]);
      surfaceQuads.push_back(qId);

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

    std::vector<QuadId> filteredQuads;
    for (QuadId qId : surfaceQuads) {
      if (quadToNormal[qId] == missingAxis) {
        Voxel v = nodes[quads[qId][0]];
        if (averageSign == POSITIVE)
          v[missingAxis]--;
        if (m.getId(v) == NO_AXIS)
          continue;
      }
      filteredQuads.push_back(qId);
    }

    surfaces.push_back({
        .quads = std::move(filteredQuads),
        .normal = missingAxis,
        .sign = averageSign,
        .regions = std::move(encounteredRegions),
        .isInternal = false,
    });
  }

  // ==========================================================
  // 2. CREATE PRIMAL REGIONS
  // ==========================================================

  std::vector<PrimalRegion> primalRegions;

  for (const DualRegion &region : m.regions) {
    bool missingChild = false;
    std::set<DualRegionId> dualRegionIds = getBox(region.id, missingChild);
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

    PrimalRegion &primalRegion = primalRegions.emplace_back();

    primalRegion.parametricOffset = parametricOffset;

    size_t i = 0;

    for (DualRegionId id : dualRegionIds) {
      primalRegion.dualRegions[i] = id;
      primalRegion.corners[i] = nodes[regionCorners[id]];
      i++;
    }

    // Associate already existing surfaces with this primal region.
    for (SurfaceId surfaceId = 0; surfaceId < surfaces.size(); ++surfaceId) {

      const Surface &surface = surfaces[surfaceId];

      if (!surface.allRegionsInSet(dualRegionIds))
        continue;

      SurfaceId &primalSurfaceId =
          primalRegion.getSurfaceId(surface.normal, surface.sign);

      assert(primalSurfaceId == NO_SURFACE);
      primalSurfaceId = surfaceId;
    }

    primalRegion.reorderDualRegionsToVTK(m);
  }

  // ==========================================================
  // 3. FLOOD FILL VOXELS
  // ==========================================================

  const auto dim = m.voxels.dimensions();

  Eigen::Tensor<PrimalRegionId, DIMENSION> voxelToPrimalRegion(dim[0], dim[1],
                                                               dim[2]);

  voxelToPrimalRegion.setConstant(NO_PRIMAL_REGION);

  // Initialize the flooding queue with all boundary voxels.
  struct QueueElement {
    Voxel voxel;
    PrimalRegionId prId;
    double score;

    bool operator<(const QueueElement &other) const {
      return score < other.score;
    }
  };
  std::priority_queue<QueueElement> queue;

  auto processQueueElement = [&](QueueElement &qElement) {
    Voxel v = qElement.voxel;
    PrimalRegionId prId = voxelToPrimalRegion(v.x(), v.y(), v.z());
    if (prId != NO_PRIMAL_REGION)
      return;
    voxelToPrimalRegion(v.x(), v.y(), v.z()) = qElement.prId;
    prId = qElement.prId;
    primalRegions[prId].voxels.push_back(v);

    assert(prId != NO_PRIMAL_REGION);

    primalRegions[prId].startVoxel = primalRegions[prId].startVoxel.cwiseMin(v);
    primalRegions[prId].endVoxel = primalRegions[prId].endVoxel.cwiseMax(v);

    for (const Voxel &neighbor : m.getCrossNeighbours(v)) {
      if (voxelToPrimalRegion(neighbor.x(), neighbor.y(), neighbor.z()) !=
          NO_PRIMAL_REGION)
        continue;

      double score = 0.0;

      for (const Voxel &n : m.getCubeNeighbours(neighbor)) {
        PrimalRegionId neighborRegion =
            voxelToPrimalRegion(n.x(), n.y(), n.z());

        auto dist = (n - v).norm();
        if (neighborRegion == prId)
          score += std::pow(dist, 3);
        else if (neighborRegion != NO_PRIMAL_REGION)
          score -= std::pow(dist, 3);
      }

      // queue.push({neighbor, prId, score});
    }
  };

  // Initialize primal regions from their existing boundary surfaces.
  for (PrimalRegionId prId = 0; prId < primalRegions.size(); ++prId) {

    for (SurfaceId sId : primalRegions[prId].surfaceIds) {

      if (sId == NO_SURFACE)
        continue;

      const Surface &surface = surfaces[sId];

      for (QuadId qId : surface.quads) {

        Voxel v = nodes[quads[qId][0]];

        if (quadToNormalSign[qId] == POSITIVE)
          v[quadToNormal[qId]]--;

        assert(v.x() >= 0 && v.y() >= 0 && v.z() >= 0);
        assert(v.x() < dim[0] && v.y() < dim[1] && v.z() < dim[2]);

        if (voxelToPrimalRegion(v.x(), v.y(), v.z()) != NO_PRIMAL_REGION)
          continue;
        QueueElement qElement = {v, prId, 10000};
        processQueueElement(qElement);
      }
    }
  }

  // Flood the remaining voxels.
  while (!queue.empty()) {
    QueueElement topQueue = queue.top();
    queue.pop();
    processQueueElement(topQueue);
  }

  // Finalize voxel bounding boxes and check coverage.
  size_t amountColoredVoxel = 0;

  for (PrimalRegion &pr : primalRegions) {
    pr.endVoxel += Voxel::Ones();
    amountColoredVoxel += pr.voxels.size();
  }

  if (amountColoredVoxel != m.nbVoxel)
    std::cerr << " WARNING: flooding didnt include every voxel " << std::endl;

  // ==========================================================
  // 4. CREATE THE SIX SURFACES OF EACH PRIMAL REGION
  // ==========================================================

  for (PrimalRegion &primalRegion : primalRegions) {

    for (Axis axis = 0; axis < DIMENSION; ++axis) {

      for (IntegerSign sign : {POSITIVE, NEGATIVE}) {

        SurfaceId &primalSurfaceId = primalRegion.getSurfaceId(axis, sign);

        // A surface may already have been found during
        // the initial surface flood fill.
        if (primalSurfaceId != NO_SURFACE)
          continue;

        std::array<DualRegionId, NB_NODE_PER_QUAD> faceDualRegions =
            primalRegion.getRegionFromFace(axis, sign);

        SurfaceId createdSurfaceId = surfaces.size();

        Surface &surface = surfaces.emplace_back();

        surface.isInternal = true;
        surface.normal = axis;
        surface.sign = sign;

        for (DualRegionId rId : faceDualRegions) {

          Voxel regionNormals = primalRegion.getRegionNormals(rId);

          assert(regionNormals[axis] == (sign == POSITIVE ? 1 : -1));

          surface.regions.insert(rId);
        }

        primalSurfaceId = createdSurfaceId;
      }
    }
  }

  // ==========================================================
  // 5. ATTRIBUTE VOXELS TO SURFACES
  // ==========================================================

  for (PrimalRegionId primalRegionId = 0; primalRegionId < primalRegions.size();
       primalRegionId++) {
    PrimalRegion &primalRegion = primalRegions[primalRegionId];
    for (Voxel &v : primalRegion.voxels) {
      auto neighbours = m.getCrossNeighbours(v, {true, true, true}, true);
      for (auto &n : neighbours) {
        PrimalRegionId voxelPrId = voxelToPrimalRegion(n.x(), n.y(), n.z());
        if (voxelPrId == primalRegionId)
          continue;
        Voxel dir = n - v;
        Axis axis = 0;
        for (Axis a = 1; a < DIMENSION; a++)
          if (std::abs(dir[a]) > std::abs(dir[axis]))
            axis = a;
        IntegerSign sign = dir[axis] < 0 ? NEGATIVE : POSITIVE;

        Vertex testVertex = n.cast<double>() + Vertex(0.5, 0.5, 0.5);
        testVertex += v.cast<double>() + Vertex(0.5, 0.5, 0.5);
        testVertex /= 2.0;
        SurfaceId surfaceId = primalRegion.getSurfaceFromPosition(testVertex);
        assert(surfaceId != NO_SURFACE);
        Surface &surface = surfaces[surfaceId];
        DualRegionId rId = m.voxelToRegion(v.x(), v.y(), v.z());
        // surface.quads.push_back(addQuad(v, rId, axis, sign));
      }
    }
  }

  // Validate that every primal region has six surfaces.
  for (const PrimalRegion &primalRegion : primalRegions) {
    for (SurfaceId sId : primalRegion.surfaceIds)
      assert(sId != NO_SURFACE);
  }

  return primalRegions;
}
