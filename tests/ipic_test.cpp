#include <iostream>
#include <stdexcept>

#include "fluidsim.h"

static void check(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

static void test_transport() {
  ipic::Source s{Vector2s(4, -2), Vector2s(2, 3), Matrix2s::Identity(), false};
  s.C(0, 1) = 3;
  Vector2s x, m;
  Matrix2s C;
  // Shear with det F = 1. J = [[1,0],[-0.5,1]], and APIC2D stores A transposed.
  auto shear = [](const Vector2s& p) { return Vector2s(p.y() * 0.5f, 0); };
  ipic::transport(s, 0.5f, true, false, shear, x, m, C);
  Matrix2s expected;
  expected << 1, 2.5f, 0, 1;
  check(x.isApprox(Vector2s(3, -2)) && m.isApprox(Vector2s(2, 2)), "incorrect inverse transpose");
  check(C.isApprox(expected), "incorrect affine orientation");

  // The quadratic part leaves J at the center unchanged. H uses m=(2,2),
  // giving H=[[4,6],[6,-4]], including the mixed derivative.
  auto curved = [&](const Vector2s& p) {
    const Vector2s r = p - s.x;
    return Vector2s(0.5f * p.y() + r.x() * r.x(), 3 * r.x() * r.y() - r.y() * r.y());
  };
  ipic::transport(s, 0.5f, true, false, curved, x, m, C);
  expected << -3, -1.5f, -6, 8;
  check(C.isApprox(expected), "incorrect contracted Hessian");
  ipic::transport(s, 0.5f, false, false, curved, x, m, C);
  check(C(0, 1) == 2.5f, "constant-Jacobian option ignored");

  auto collapse = [](const Vector2s& p) { return Vector2s(-p.x(), 0); };
  ipic::transport(s, 1, true, false, collapse, x, m, C);
  check(x.x() == 0 && m == s.velocity && C == s.C, "singular map should fall back to APIC");

  // det J = 0.994 is halfway between the strict thresholds.
  auto expand = [](const Vector2s& p) { return Vector2s((1 / 0.994f - 1) * p.x(), 0); };
  ipic::transport(s, 1, false, false, expand, x, m, C);
  check(std::abs(m.x() - 1.994f) < 1e-5f && std::abs(C(0, 0) - 0.997f) < 1e-5f, "incorrect limiter");
  ipic::transport(s, 1, false, true, expand, x, m, C);
  check(std::abs(m.x() - 1.988f) < 1e-5f, "loose limiter ignored");

  s.surface = true;
  s.C.setZero();
  ipic::transport(s, 1, true, false, shear, x, m, C);
  check(x.isApprox(Vector2s(3, -2)) && m == s.velocity && C.isZero(), "surface impulse stretched");
}

static void test_free_fall() {
  FluidSim sim;
  const Vector2s center(10.5f, 10.5f);
  sim.initialize(Vector2s::Zero(), 20, 20, 20, 1);
  sim.set_integration_scheme(FluidSim::IT_IPIC);
  sim.set_root_boundary(FluidSim::Boundary(center, Vector2s(8, 0), FluidSim::BT_CIRCLE, true));
  sim.update_boundary();
  sim.add_particle(Particle(center, Vector2s::Zero(), 0.7f, 1));
  // For a freely falling single particle the half-step velocity is exact.
  const scalar dt = 0.005f;
  for (int i = 1; i <= 4; ++i) {
    sim.advance(dt);
    const Particle& p = sim.get_particles().front();
    const scalar t = dt * i;
    check(std::abs(p.x_.y() - (center.y() - 490.5f * t * t)) < 1e-4f, "midpoint trajectory incorrect");
    check(std::abs(p.v_.y() + 981 * t) < 1e-3f, "gravity applied more than once or FLIP delta incorrect");
    check(p.c_.isZero(), "surface FLIP retained an affine component");
  }
}

static void test_liquid() {
  FluidSim sim;
  sim.initialize(Vector2s::Zero(), 100, 100, 100, 1);
  sim.set_integration_scheme(FluidSim::IT_IPIC);
  const Vector2s center(50, 50);
  sim.set_root_boundary(FluidSim::Boundary(center, Vector2s(40, 0), FluidSim::BT_CIRCLE, true));
  sim.update_boundary();
  sim.init_random_particles();
  const auto count = sim.get_particles().size();
  sim.paint_velocity(center, 4, Vector2s(50, 20));
  bool affine = false;
  for (int i = 0; i < 120; ++i) {
    sim.advance(std::min(1 / 120.f, 2 * sim.compute_cfl()));
    for (const auto& p : sim.get_particles()) {
      check(p.x_.allFinite() && p.v_.allFinite() && p.c_.allFinite(), "nonfinite liquid state");
      check((p.x_ - center).norm() < 43, "particle escaped");
      affine |= p.c_.squaredNorm() > 0.01f;
    }
  }
  check(count > 0 && sim.get_particles().size() == count && affine, "no interior affine particles");

  // A live switch must preserve physical state and invalidate the old IPIC grid.
  for (auto scheme : {FluidSim::IT_FLIP, FluidSim::IT_RPIC, FluidSim::IT_ASFLIP, FluidSim::IT_IPIC, FluidSim::IT_APIC}) {
    const Vector2s x = sim.get_particles().front().x_, v = sim.get_particles().front().v_;
    sim.set_integration_scheme(scheme);
    sim.set_velocity_order(FluidSim::VO_RK4);
    check(sim.get_particles().front().x_ == x && sim.get_particles().front().v_ == v, "live switch reset the particle state");
    for (const auto& p : sim.get_particles()) {
      if (scheme == FluidSim::IT_FLIP) check(p.c_.isZero(), "FLIP inherited an affine term");
      check(p.logJ_ == 0, "stale ASFLIP history");
    }
    sim.advance(std::min(1 / 120.f, 2 * sim.compute_cfl()));
    check(sim.get_particles().size() == count && sim.get_particles().front().v_.allFinite(), "failed to resume simulation");
  }
}

int main() {
  test_transport();
  test_free_fall();
  test_liquid();
  std::cout << "IPIC regression checks passed\n";
}
