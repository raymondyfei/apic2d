#pragma once

#include <algorithm>
#include <cmath>
#include "math_defs.h"

namespace ipic {

// Frozen time-n data shared by both stages of Sancho et al. (2024), Alg. 2.
// Like APIC2D's Particle, store gradients in columns (C = A^T).
struct Source {
  Vector2s x, velocity;
  Matrix2s C;
  bool surface;
};

// Displacements instead of absolute positions avoid subtracting large world
// coordinates. The identity contributes to the first derivative only.
template <class Displacement>
void transport(const Source& s, scalar dx, bool hessian, bool loose, const Displacement& move,
               Vector2s& x, Vector2s& impulse, Matrix2s& C) {
  const Vector2s d = move(s.x);
  x = s.x + d;
  impulse = s.velocity;
  C = s.C;
  if (s.surface) return;  // FLIP, without an affine component.

  const scalar h = dx * 0.5f;
  const Vector2s ex(h, 0), ey(0, h);
  const Vector2s xp = move(s.x + ex), xm = move(s.x - ex);
  const Vector2s yp = move(s.x + ey), ym = move(s.x - ey);
  Matrix2s F = Matrix2s::Identity();
  F.col(0) += (xp - xm) / dx;
  F.col(1) += (yp - ym) / dx;

  // Equations 24, 27–28. Reject folds and near-singular maps before inversion.
  const scalar det = F.determinant();
  if (det <= 0.5f) return;
  const scalar alpha = loose ? 0.8f : 0.99f, beta = loose ? 0.9f : 0.998f;
  const scalar q = (1 - std::abs(1 / det - 1) - alpha) / (beta - alpha);
  if (q <= 0) return;
  const scalar w = q >= 1 ? 1 : q * q * (3 - 2 * q);
  const Matrix2s J = F.inverse().transpose();
  const Vector2s m = J * s.velocity;
  Matrix2s corrected = s.C;
  if (hessian) {
    // Eq. 26: contract each second derivative of the flow map with
    // the *unblended* impulse. The resulting Hessian is symmetric.
    const Vector2s mixed = move(s.x + ex + ey) - move(s.x + ex - ey)
                         - move(s.x - ex + ey) + move(s.x - ex - ey);
    const scalar xy = m.dot(mixed) / (dx * dx);
    corrected(0, 0) -= m.dot(xp + xm - 2 * d) / (h * h);
    corrected(1, 1) -= m.dot(yp + ym - 2 * d) / (h * h);
    corrected(0, 1) -= xy;
    corrected(1, 0) -= xy;
  }
  impulse += w * (m - s.velocity);
  C += w * (corrected * J.transpose() - s.C);
}

}  // namespace ipic
