#ifndef SHAPE_FUNCTIONS_HPP
#define SHAPE_FUNCTIONS_HPP

#include "constants.hpp"
#include "ids.hpp"
#include <Eigen/Core>

inline Eigen::Matrix3d computeHexaJacobian(const std::array<Vertex, 8> &nodes,
                                           const Vertex refPoint = {0.0, 0.0,
                                                                    0.0}) {

  const double xi = refPoint.x();
  const double eta = refPoint.y();
  const double zeta = refPoint.z();

  Eigen::Matrix3d J = Eigen::Matrix3d::Zero();

  for (int i = 0; i < 8; ++i) {
    const double a = signedHexOffsets[i][0];
    const double b = signedHexOffsets[i][1];
    const double c = signedHexOffsets[i][2];

    const double dN_dxi = (a / 8.0) * (1.0 + b * eta) * (1.0 + c * zeta);

    const double dN_deta = (b / 8.0) * (1.0 + a * xi) * (1.0 + c * zeta);

    const double dN_dzeta = (c / 8.0) * (1.0 + a * xi) * (1.0 + b * eta);

    Eigen::Vector3d dN(dN_dxi, dN_deta, dN_dzeta);

    J += nodes[i] * dN.transpose();
  }

  return J;
}

#endif
