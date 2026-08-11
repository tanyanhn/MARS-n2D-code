#include <cmath>

#include "InterfaceTracking/XorArea.h"
#include "testHeader.h"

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
