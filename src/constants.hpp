#ifndef CONSTANTS_HPP
#define CONSTANTS_HPP

#include "ids.hpp"
#include <cstddef>
#include <limits>
#include <sys/types.h>

const double mind = std::numeric_limits<double>::min();
const double maxd = std::numeric_limits<double>::max();

const size_t DIMENSION = 3;
const size_t NB_NODE_PER_TRI = 3;
const size_t NB_NODE_PER_QUAD = 4;
const size_t NB_NODE_PER_TET = 4;
const size_t NB_NODE_PER_HEX = 8;
const size_t NB_EDGE_PER_HEX = 12;
const size_t NB_UNKNOWN_PER_TET = NB_NODE_PER_TET * DIMENSION;

const size_t NB_FACE_PER_HEX = 6;

const ssize_t UNDEFINED_ELEMENT = -1;

const int INT_NAN = std::numeric_limits<int>::max();

const double MIN_QUALITY_INCREASE_PER_LOOP = 0.1;

const Voxel signedHexOffsets[8] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1},
                                   {-1, 1, -1},  {-1, -1, 1}, {1, -1, 1},
                                   {1, 1, 1},    {-1, 1, 1}};
const Voxel hexOffsets[8] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                             {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
;
const Eigen::Vector2i quadOffsets[] = {
    Eigen::Vector2i(0, 0),
    Eigen::Vector2i(0, 1),
    Eigen::Vector2i(1, 1),
    Eigen::Vector2i(1, 0),
};

constexpr double gaussValue = 0.5773502691896257645;

const std::array<Voxel, 6> signedDirections = {Voxel(1, 0, 0), Voxel(-1, 0, 0),
                                               Voxel(0, 1, 0), Voxel(0, -1, 0),
                                               Voxel(0, 0, 1), Voxel(0, 0, -1)};
#endif
