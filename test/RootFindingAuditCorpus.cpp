#include <cmath>

#include "InterfaceTracking/XorArea.h"
#include "testHeader.h"

namespace {
class ScalarRootStrategyGuard {
 public:
  ScalarRootStrategyGuard() : previous_(scalarRootStrategy()) {}
  ~ScalarRootStrategyGuard() { setScalarRootStrategy(previous_); }

 private:
  ScalarRootStrategy previous_;
};

template <int Order>
void requireCurveClose(const Curve<2, Order>& lhs, const Curve<2, Order>& rhs,
                       Real tol) {
  REQUIRE(lhs.getKnots().size() == rhs.getKnots().size());
  REQUIRE(lhs.getPolys().size() == rhs.getPolys().size());
  for (std::size_t i = 0; i < lhs.getKnots().size(); ++i)
    REQUIRE(std::abs(lhs.getKnots()[i] - rhs.getKnots()[i]) <= tol);
  for (std::size_t i = 0; i < lhs.getPolys().size(); ++i)
    for (int coefficient = 0; coefficient < Order; ++coefficient)
      REQUIRE(norm(lhs.getPolys()[i][coefficient] -
                   rhs.getPolys()[i][coefficient]) <= tol);
}

template <int Order>
void requireCutCellClose(
    const vector<vector<YinSetPtr<Order>>>& legacyCells,
    const vector<vector<vector<Curve<2, Order>>>>& legacyBoundary,
    const vector<vector<int>>& legacyTags,
    const vector<vector<YinSetPtr<Order>>>& hybridCells,
    const vector<vector<vector<Curve<2, Order>>>>& hybridBoundary,
    const vector<vector<int>>& hybridTags, Real tol) {
  REQUIRE(legacyTags == hybridTags);
  REQUIRE(legacyCells.size() == hybridCells.size());
  REQUIRE(legacyBoundary.size() == hybridBoundary.size());
  for (std::size_t i = 0; i < legacyCells.size(); ++i) {
    REQUIRE(legacyCells[i].size() == hybridCells[i].size());
    REQUIRE(legacyBoundary[i].size() == hybridBoundary[i].size());
    for (std::size_t j = 0; j < legacyCells[i].size(); ++j) {
      REQUIRE(static_cast<bool>(legacyCells[i][j]) ==
              static_cast<bool>(hybridCells[i][j]));
      if (legacyCells[i][j]) {
        const auto& legacyCycles = legacyCells[i][j]->getBoundaryCycles();
        const auto& hybridCycles = hybridCells[i][j]->getBoundaryCycles();
        REQUIRE(legacyCycles.size() == hybridCycles.size());
        for (std::size_t k = 0; k < legacyCycles.size(); ++k)
          requireCurveClose(legacyCycles[k], hybridCycles[k], tol);
      }

      REQUIRE(legacyBoundary[i][j].size() == hybridBoundary[i][j].size());
      for (std::size_t k = 0; k < legacyBoundary[i][j].size(); ++k)
        requireCurveClose(legacyBoundary[i][j][k], hybridBoundary[i][j][k],
                          tol);
    }
  }
}
}  // namespace

TEST_CASE("Xor-area spline intersection audit corpus",
          "[RootFindingAudit][XorArea]") {
  constexpr int Order = 4;
  const Point center{0.5, 0.5};
  const auto inner = Generator::createEllipse<Order>(center, 0.25, 0.05);
  const auto outer = Generator::createEllipse<Order>(center, 0.26, 0.05);
  const auto& innerCurve = inner.getBoundaryCycles().front();
  const auto& outerCurve = outer.getBoundaryCycles().front();

  const Real difference = xorArea(innerCurve, outerCurve, 1e-12);
  REQUIRE(std::isfinite(difference));
  REQUIRE(difference > 0);
}

TEST_CASE("Legacy and hybrid cut-cell geometry agree",
          "[RootFindingAudit][StrategyAB]") {
  constexpr int Order = 4;
  ScalarRootStrategyGuard strategyGuard;
  const auto ellipse =
      Generator::createEllipse<Order>(Point{0.5, 0.5}, 0.25, 0.01);
  const Box<2> box(0, 63);
  const Interval<2> range{0, 1};

  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  auto [legacyCells, legacyBoundary, legacyTags] =
      ellipse.cutCell(box, range, false);
  setScalarRootStrategy(ScalarRootStrategy::EndpointSecantNewtonFallback);
  auto [hybridCells, hybridBoundary, hybridTags] =
      ellipse.cutCell(box, range, false);

  requireCutCellClose(legacyCells, legacyBoundary, legacyTags, hybridCells,
                      hybridBoundary, hybridTags, 2e-11);
}
