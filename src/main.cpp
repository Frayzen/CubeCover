#include "cubifier.hpp"
#include "dual_saver.hpp"
#include "ids.hpp"
#include "mesh_loader.hpp"
#include "primal_region.hpp"
#include "signed_axis.hpp"
#include "surface_mesh.hpp"
#include "voxel_mesh.hpp"
#include "voxel_mesh_saver.hpp"
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <Eigen/Eigen>
#include <Eigen/Eigenvalues>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char *argv[]) {
  if (argc != 2) {
    std::cerr << "Usage: " << argv[0] << " <mesh-file.vtu|mesh-file.vtk>\n";
    return EXIT_FAILURE;
  }

  TetrahedralMesh tetMesh;
  if (!loadTetrahedralMesh(argv[1], tetMesh)) {
    return EXIT_FAILURE;
  }

  std::cout << "READ MESH" << std::endl;
  VoxelMesh mesh(tetMesh, 30);
  mesh.voxelSize = 1;
  mesh.origin = Vertex(0, 0, 0);
  std::cout << "FINISH MESH" << std::endl;

  std::vector<Voxel> junctions;
// #define COMPUTEJUNCTIONS
#ifdef COMPUTEJUNCTIONS
  // #include "junctions.hpp"
  SurfacePatches patches = buildSurfacePatches(tetMesh);
  std::vector<size_t> patchIds(tetMesh.nbBoundaryFace);
  std::fill(patchIds.begin(), patchIds.end(), 0);
  size_t curPatch = 0;
  for (auto patch : patches.patches) {
    for (FaceId f : patch) {
      patchIds[f] = curPatch;
      assert(f < tetMesh.nbBoundaryFace);
    }
    curPatch++;
  }

  junctions = computeMedialAxisJunctions(mesh, patches);
  std::cout << "FOUND " << junctions.size() << " JUNCTIONS " << std::endl;

  MeshSaver tetMeshSaver(tetMesh, "patches.vtu");
  tetMeshSaver.addField<ElementType::FaceBoundaryType>("patchIds", patchIds);
  tetMeshSaver.saveMesh();
  tetMeshSaver.saveFaces();
#endif

  // B6
  // Voxel mid = mesh.bounds() / 3;
  // for (Axis d = 0; d < DIMENSION; d++) {
  //   mesh.cut(d, mid);
  // }
  // mid.y() *= 2;
  // mid.z() *= 2;
  // for (Axis d = 1; d < DIMENSION; d++) {
  //   mesh.cut(d, mid);
  // }
  // Voxel t(mesh.bounds().x() - 8, 5, 5);
  // mesh.cut(0, t);

  // B0
  Voxel mid = mesh.bounds() / 2;
  for (Axis d = 0; d < DIMENSION; d++) {
    mesh.cut(d, mid);
  }
  // mesh.cut(2, mesh.bounds() / 4);
  // mesh.cut(0, mesh.bounds() / 7);
  // mesh.cut(0, (6 * mesh.bounds()) / 7);
  // mid.y() *= 2;
  // mid.z() *= 2;
  // for (Axis d = 1; d < DIMENSION; d++) {
  //   mesh.cut(d, mid);
  // }

  // Voxel t(mesh.bounds().x() - 8, 5, 5);
  // mesh.cut(0, t);

  // mid = mesh.bounds() / 2;
  // mid.x() /= 2;
  // mid.y() *= 1.5;
  // mid.z() *= 1.3;
  // for (Axis d = 0; d < DIMENSION; d++) {
  //   mesh.cut(d, mid);
  // }

  // mid = Voxel(2, 2, mesh.bounds().z() - 8);
  // assert(mesh.cut(2, mid));
  // mesh.cut(0, mesh.bounds() / 7);
  // mesh.cut(0, (6 * mesh.bounds()) / 7);

  // mesh.cut(2, mesh.bounds() / 4);
  // Voxel cut = (3 * mesh.bounds()) / 4;
  // cut.z() -= 11;
  // mesh.cut(2, cut);

  mesh.updateBoundaryNormals();

  // for (Axis d = 0; d < DIMENSION; d++) {
  //   mesh.saveDotfile(d, "region_adjacency" + std::to_string(d) + ".dot");
  // }

  std::vector<Voxel> corners;
  saveDual("dual.vtu", mesh);

#define COMPUTEPRIMALS
#ifdef COMPUTEPRIMALS
  std::vector<PrimalRegion> primalRegions = buildPrimalRegions(mesh);
  size_t i = 0;
  for (PrimalRegion &pr : primalRegions) {
    SurfaceMesh surfaceMesh(pr);
    surfaceMesh.exportMesh("test" + std::to_string(i) + ".vtu");
    Cubifier cubifier(surfaceMesh);
    cubifier.computeHeuristics();
    cubifier.exportMesh("cubifier" + std::to_string(i) + ".vtu");
    cubifier.exportProjection("cubifierproject" + std::to_string(i) + ".vtu",
                              0.1);
    i++;
  }
#endif

  VoxelMeshSaver saver(mesh);

  std::vector<bool> junctionFlags(mesh.nbVoxel);
  std::fill(junctionFlags.begin(), junctionFlags.end(), false);
  for (auto voxel : junctions)
    junctionFlags[mesh.getId(voxel)] = true;

  std::vector<bool> cornerFlag(mesh.nbVoxel, false);

  std::vector<bool> allowedCutX(mesh.nbVoxel);
  std::vector<bool> allowedCutY(mesh.nbVoxel);
  std::vector<bool> allowedCutZ(mesh.nbVoxel);

  std::vector<bool> boundaryFlag(mesh.nbVoxel);

  std::vector<size_t> colors(mesh.nbVoxel);
  std::fill(colors.begin(), colors.end(), NO_DUAL_REGION);

  std::vector<double> boundaryXNormal(mesh.nbVoxel);
  std::vector<double> boundaryYNormal(mesh.nbVoxel);
  std::vector<double> noundaryZNormal(mesh.nbVoxel);

  std::vector<double> xNormal(mesh.nbVoxel);
  std::vector<double> yNormal(mesh.nbVoxel);
  std::vector<double> zNormal(mesh.nbVoxel);

  for (size_t i = 0; i < mesh.voxels.dimension(0); i++) {
    for (size_t j = 0; j < mesh.voxels.dimension(1); j++) {
      for (size_t k = 0; k < mesh.voxels.dimension(2); k++) {
        Voxel v(i, j, k);
        VoxelId id = mesh.getId(v);
        if (id == NO_VOXEL)
          continue;
        DualRegionId regionId = mesh.voxelToRegion(i, j, k);
        DualRegion &region = mesh.regions[regionId];
        colors[id] = regionId;

        boundaryXNormal[id] = getIntegerSignValue(region.boundaryNormals[0]);
        boundaryYNormal[id] = getIntegerSignValue(region.boundaryNormals[1]);
        noundaryZNormal[id] = getIntegerSignValue(region.boundaryNormals[2]);

        xNormal[id] = getIntegerSignValue(region.facesNormals[0]);
        yNormal[id] = getIntegerSignValue(region.facesNormals[1]);
        zNormal[id] = getIntegerSignValue(region.facesNormals[2]);

        boundaryFlag[id] = mesh.voxelBoundaryFlag(i, j, k);

        allowedCutX[id] = mesh.isCutAllowed(0, v);
        allowedCutY[id] = mesh.isCutAllowed(1, v);
        allowedCutZ[id] = mesh.isCutAllowed(2, v);
      }
    }
  }

  saver.addField("boundaryFlag", boundaryFlag);
  saver.addField("region", colors);
  saver.addField("xBoundaryNormal", boundaryXNormal);
  saver.addField("yBoundaryNormal", boundaryYNormal);
  saver.addField("zBoundaryNormal", noundaryZNormal);
  saver.addField("xNormal", xNormal);
  saver.addField("yNormal", yNormal);
  saver.addField("zNormal", zNormal);
  saver.addField("junctionFlag", junctionFlags);
  saver.addField("allowedCutX", allowedCutX);
  saver.addField("allowedCutY", allowedCutY);
  saver.addField("allowedCutZ", allowedCutZ);

#ifdef COMPUTEPRIMALS
  std::vector<double> primalRegionId(mesh.nbVoxel, NO_PRIMAL_REGION);
  for (PrimalRegion &p : primalRegions)
    for (Voxel v : p.voxels) {
      assert(primalRegionId[mesh.getId(v)] == NO_PRIMAL_REGION);
      primalRegionId[mesh.getId(v)] = p.id;
      for (const Voxel &c : p.corners)
        if (c == v)
          cornerFlag[mesh.getId(v)] = true;
    }
  saver.addField("primalRegionId", primalRegionId);
  saver.addField("cornerFlag", cornerFlag);
#endif

  saver.saveMesh();
}
