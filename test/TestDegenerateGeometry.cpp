// Regression tests of degenerate input: empty sets, zero lengths, coinciding
// points. Each case failed or crashed before the code it covers was corrected.
#include <sstream>

#include "InterfaceTracking/ComputeError.h"
#include "Marsn2D/HLGeneratorFactory.h"
#include "YinSet/CutCellHelper.h"
#include "YinSet/PastingMap.h"
#include "YinSet/PointsLocater.h"
#include "YinSet/SegmentsIntersector.h"
#include "YinSet/SimplicialComplex.h"
#include "testHeader.h"

namespace {
template <int Order>
Curve<2, Order> polyline(const vector<Point>& pts) {
  Curve<2, Order> res;
  for (size_t i = 0; i + 1 < pts.size(); ++i)
    res.concat(createLineSegment<Order>(pts[i], pts[i + 1]));
  return res;
}

template <int Order>
YinSet<2, Order> makeYinSet(const vector<Curve<2, Order>>& curves, Real tol) {
  vector<OrientedJordanCurve<2, Order>> loops(curves.begin(), curves.end());
  return YinSet<2, Order>(SegmentedRealizableSpadjor<Order>(loops), tol);
}
}  // namespace

TEST_CASE("Exact extraction up to a knot has no zero-length piece.",
          "[Regression][Curve]") {
  auto crv = polyline<4>({{0, 0}, {1, 0}, {1, 2}, {0, 2}});
  auto knots = crv.getKnots();
  for (size_t i = 1; i < 4; ++i) {
    auto head = crv.extract(knots[0], knots[i], 1e-12, true);
    REQUIRE(head.getPolys().size() == i);
    REQUIRE(head.getKnots().back() == knots[i]);
  }
}

TEST_CASE("Initial marks without given fixed flags.", "[Regression][Curve]") {
  auto crv = createRect<4>({0, 0}, {1, 1});
  vector<int> fixed;
  auto bounds = [](const vector<Real>& curv, vector<Real>& hL, Real&, Real&,
                   Real base) { hL.assign(curv.size(), base); };
  auto params = crv.curvatureBoundParams({4, 0, 1, 1}, fixed, 0.5, bounds);
  REQUIRE(params.size() == fixed.size());
  REQUIRE(std::is_sorted(params.begin(), params.end()));
  REQUIRE(params.front() == 0);
  REQUIRE(params.back() == 4);
  for (size_t i = 1; i < params.size(); ++i)
    REQUIRE(norm(crv(params[i]) - crv(params[i - 1])) <= 0.6 * 0.5 + 1e-12);
}

TEST_CASE("Locate a point above or below a vertex of the boundary.",
          "[Regression][Locate]") {
  const Real tol = GENERATE(1e-14, 1e-10, 1e-6);
  const bool reversed = GENERATE(false, true);
  // closed curves whose x has an extremum at some of the pieces' common points
  vector<Curve<2, 4>> shapes{
      polyline<4>({{0, 0}, {1, .5}, {0, 1}, {0, 0}}),
      polyline<4>({{0, 0}, {1, 0}, {1, 1}, {.5, .5}, {0, 0}}),
      polyline<4>({{0, 0}, {1.5, -.2}, {.7, .5}, {1.3, 1.2}, {0, 1}, {0, 0}}),
      InterfaceGraphFactory::createEllipse<4>({0, 0}, {1, .8}, 0.3)
          .getBoundaryCycles()[0]};
  for (const auto& shape : shapes) {
    OrientedJordanCurve<2, 4> crv(reversed ? shape.reverse() : shape);
    const bool bounded = area(crv, tol) > 0;
    auto locate = [&](Point q) {
      return PointsLocater(tol)(vector<OrientedJordanCurve<2, 4>>{crv}, {q},
                                bounded)[0];
    };
    for (const auto& poly : crv.getPolys()) {
      REQUIRE(locate(poly[0]) == 0);
      for (Real dy : {-.35, -.15, -.07, .07, .15, .35}) {
        const Point q = poly[0] + Point{0, dy};
        const int left = locate(q - Point{1e-4, 0});
        if (left == locate(q + Point{1e-4, 0})) REQUIRE(locate(q) == left);
      }
    }
  }
}

TEST_CASE("Adaptive spacing outside of the curvature range.",
          "[Regression][Curvature]") {
  auto hl = Marsn2D::HLGeneratorFactory::create(0.1, 5, 10, 0.1,
                                                [](Real x) { return x; });
  Real lower, upper;
  for (auto curv : {vector<Real>{20, 40}, vector<Real>{1, 2}}) {
    vector<Real> hL;
    hl(curv, hL, lower, upper, 0.5);
    for (auto h : hL) REQUIRE(h == 0.5);
  }
}

TEST_CASE("Kinks of an empty complex.", "[Regression][SimplicialComplex]") {
  using Sim = Simplex<int>;
  SimplicialComplex<int> kinks;
  const Sim vertex{std::initializer_list<int>{3}};
  REQUIRE(!kinks.contain(vertex));
  REQUIRE(kinks.erase(vertex) == 0);
  kinks.insert(vertex);
  REQUIRE(kinks.contain(vertex));
  REQUIRE(!kinks.contain(Sim{std::initializer_list<int>{3, 4}}));
  REQUIRE(kinks.erase(vertex) == 1);
  REQUIRE(!kinks.contain(vertex));
}

TEST_CASE("Locate a point by a Jordan curve.", "[Regression][Locate]") {
  OrientedJordanCurve<2, 4> rect(createRect<4>({0, 0}, {1, 1}));
  using Result = OrientedJordanCurve<2, 4>::LocateResult;
  REQUIRE(rect.locate({0.4, 0.3}, 1e-10) == Result::INSIDE);
  REQUIRE(rect.locate({0.4, 1.3}, 1e-10) == Result::OUTSIDE);
  REQUIRE(rect.locate({0.4, 1.0}, 1e-10) == Result::ON_CURVE);
}

TEST_CASE("Segment of zero length.", "[Regression][SegmentsIntersector]") {
  vector<Segment<2>> segs{{Point{0, 0}, Point{1, 1}},
                          {Point{0.5, 0}, Point{0.5, 0}}};
  REQUIRE_THROWS_AS(SegmentsIntersector(1e-10)(segs), std::runtime_error);
}

TEST_CASE("Segmentation of given curves.", "[Regression][Spadjor]") {
  // two squares sharing the vertex (1, 1), given as one closed polyline.
  vector<Curve<2, 2>> curves{polyline<2>({{0, 0},
                                          {1, 0},
                                          {1, 1},
                                          {2, 1},
                                          {2, 2},
                                          {1, 2},
                                          {1, 1},
                                          {0, 1},
                                          {0, 0}})};
  REQUIRE(SegmentedRealizableSpadjor<2>(curves)
              .getOrientedJordanCurvesRef()
              .size() == 1);
  REQUIRE(SegmentedRealizableSpadjor<2>(curves, 1e-10)
              .getOrientedJordanCurvesRef()
              .size() == 2);
}

TEST_CASE("Hasse diagram of a curve with a nonzero first knot.",
          "[Regression][Hasse]") {
  auto outer = createRect<4>({0, 0}, {1, 1});
  auto tail = polyline<4>({{9, 0.4}, {0.4, 0.4}});
  const Real first = tail.getKnots().back();
  tail.concat(createRect<4>({0.4, 0.4}, {0.6, 0.6}).reverse());
  auto hole = tail.extract(first, tail.getKnots().back(), 1e-12);
  REQUIRE(hole.getKnots()[0] > 1);
  auto yinset = makeYinSet<4>({outer, hole}, 1e-10);
  REQUIRE(yinset.getBettiNumber(0) == 1);
  REQUIRE(yinset.getBettiNumber(1) == 1);
}

TEST_CASE("Cell with a tiny hole.", "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  const Real r = 2e-5;  // area 1.6e-9
  auto outer = createRect<4>({0.05, 0.05}, {0.95, 0.95});
  auto hole = createRect<4>({0.3, 0.3}, {0.3 + 2 * r, 0.3 + 2 * r}).reverse();
  auto yinset = makeYinSet<4>({outer, hole}, distTol());
  auto [cells, boundary, tags] =
      yinset.cutCell(Box<2>(0, 3), Interval<2>{Point{0, 0}, Point{1, 1}});
  REQUIRE(tags[1][1] == 0);
  REQUIRE(std::abs(cells[1][1]->area() - (0.0625 - 4 * r * r)) < 1e-14);
}

TEST_CASE("Pasting two loops at the corner of a cell.",
          "[Regression][PastingMap]") {
  // The boundary parameter of the corner is 0 for one loop and 4 for the other.
  PastingMap<4> pasting(1e-10);
  pasting.setPeriod(4);
  auto seg = [](Point a, Point b) { return createLineSegment<4>(a, b); };
  pasting.addCellEdge(seg({0, 0}, {1, 0.2}), 0., 1.2, true);
  pasting.addCellEdge(seg({1, 0.2}, {1, 0.6}), 1.2, 1.6, false);
  pasting.addCellEdge(seg({1, 0.6}, {0, 0}), 1.6, 0., false);
  pasting.addCellEdge(seg({0.6, 1}, {0.2, 1}), 2.4, 2.8, true);
  pasting.addCellEdge(seg({0.2, 1}, {0, 0}), 2.8, 0., false);
  pasting.addCellEdge(seg({0, 0}, {0.6, 1}), 4., 2.4, false);
  vector<OrientedJordanCurve<2, 4>> loops;
  pasting.formClosedLoops(loops);
  REQUIRE(loops.size() == 2);
  for (const auto& loop : loops) REQUIRE(std::abs(area(loop) - 0.2) < 1e-12);
}

TEST_CASE("Dump the cells of an empty phase.", "[Regression][YinSet]") {
  std::ostringstream os;
  dumpVecYinSet<4>({}, os);
  REQUIRE(os.str() == std::string(sizeof(int), '\0'));
}

TEST_CASE("Richardson error of a single grid.", "[Regression][Error]") {
  distTol(1e-12);
  newtonTol(1e-15);
  auto disk = InterfaceGraphFactory::createDiskGraph<4>({0.5, 0.5}, {0.2, 0.2},
                                                        0.01, {0, M_PI});
  vector<approxInterfaceGraph<4>> layers{disk};
  vector<Box<2>> boxes{Box<2>(0, 7)};
  Interval<2> range{Point{0, 0}, Point{1, 1}};
  for (const auto& phase : cutCellError(layers, disk, boxes, range, true))
    for (const auto& row : phase) REQUIRE(row.empty());
}

TEST_CASE("Locate a point beside a long edge.", "[Regression][Locate]") {
  // Both ends of the edge across q are farther from q than another boundary
  // point on the vertical line through q.
  auto locate = [](const vector<Curve<2, 4>>& curves, Point q) {
    vector<OrientedJordanCurve<2, 4>> loops(curves.begin(), curves.end());
    return PointsLocater(1e-10)(loops, {q}, true)[0];
  };
  REQUIRE(locate({polyline<4>({{0, 0}, {1, .9}, {1, 1}, {0, 0}})},
                 {.5, .51}) == -1);
  REQUIRE(locate({createRect<4>({-.1, -2}, {.1, -1}),
                  polyline<4>({{-1, -3}, {1, 3}, {-1, 3}, {-1, -3}})},
                 {-.05, 0}) == 1);
}

TEST_CASE("Locate a point whose root needs a second initial value.",
          "[Regression][Locate]") {
  newtonTol(1e-15);
  // x = 0.9 t - 2 t^2 + 1.5 t^3 increases on [0, 1]. Starting from t = 0.5,
  // the root of x = 0.37 is first found outside of the piece.
  Polynomial<4, Point> poly;
  poly[0] = Point{0, 0};
  poly[1] = Point{0.9, 1};
  poly[2] = Point{-2, 0};
  poly[3] = Point{1.5, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  crv.concat(polyline<4>({{0.4, 1}, {0, 1}, {0, 0}}));
  vector<OrientedJordanCurve<2, 4>> loops{crv};
  REQUIRE(PointsLocater(1e-12)(loops, {{0.37, 0.99}, {0.37, 0.5}}, true) ==
          vector<int>{1, -1});
}

TEST_CASE("Locate points after a failure.", "[Regression][Locate]") {
  PointsLocater locater(1e-10);
  const vector<Segment<2>> bad{{Point{0, 0}, Point{1, 1}},
                               {Point{0.5, 0}, Point{0.5, 0}}};
  const vector<Segment<2>> square{{Point{0, 0}, Point{1, 0}},
                                  {Point{1, 0}, Point{1, 1}},
                                  {Point{1, 1}, Point{0, 1}},
                                  {Point{0, 1}, Point{0, 0}}};
  REQUIRE_THROWS_AS(locater(bad, {Point{0.2, 0.5}}, true), std::runtime_error);
  REQUIRE(locater(square, {Point{0.2, 0.5}, Point{2, 0.5}}, true) ==
          vector<int>{1, -1});
}

TEST_CASE("Hasse diagram of two curves touching at a point.",
          "[Regression][Hasse]") {
  auto outer = polyline<4>(
      {{0, 0}, {4, 0}, {4, 4}, {3, 4}, {2, 3}, {1, 4}, {0, 4}, {0, 0}});
  // The curves touch at (2, 3), the middle of the first piece of the hole.
  auto hole = polyline<4>({{1, 3}, {3, 3}, {3, 1}, {1, 1}, {1, 3}});
  auto yinset = makeYinSet<4>({outer, hole}, 1e-10);
  REQUIRE(yinset.getBettiNumber(0) == 1);
  REQUIRE(yinset.getBettiNumber(1) == 1);
}

TEST_CASE("Cut cells by a curve with a nonzero first knot.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  auto tail = polyline<4>({{3.5, 0.2}, {0.2, 0.2}});
  const Real first = tail.getKnots().back();
  auto square = createRect<4>({0.2, 0.2}, {0.7, 0.7});
  tail.concat(square);
  auto shifted = tail.extract(first, tail.getKnots().back(), 1e-12);
  REQUIRE(shifted.getKnots()[0] > 1);
  for (const auto& crv : {square, shifted}) {
    auto [cells, boundary, tags] = makeYinSet<4>({crv}, distTol())
                                       .cutCell(Box<2>(0, 7),
                                                {Point{0, 0}, Point{1, 1}},
                                                true);
    Real sum = 0;
    for (const auto& row : cells)
      for (const auto& cell : row)
        if (cell) sum += cell->area();
    REQUIRE(std::abs(sum - 0.25) < 1e-12);
  }
}

TEST_CASE("Monotonic pieces without a cubic term.", "[Regression][Curve]") {
  Polynomial<4, Point> poly;  // (t, t^2 - t)
  poly[0] = Point{0, 0};
  poly[1] = Point{1, -1};
  poly[2] = Point{0, 1};
  poly[3] = Point{0, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  auto [mono, dist] = crv.makeMonotonic(0);
  REQUIRE(mono.getPolys().size() == 2);
  REQUIRE(std::abs(dist[0] - 0.5) < 1e-15);

  Polynomial<2, Real> line;  // 2 t - 1
  line[0] = -1;
  line[1] = 2;
  vector<Real> rts;
  roots(line, std::back_inserter(rts), 0);
  REQUIRE(rts == vector<Real>{0.5});
}

TEST_CASE("Grid line across a piece with a stationary midpoint.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  // x = 0.6 + 4 (t - 0.5)^3 crosses x = 0.5 at t = 0.5 - 0.025^(1/3)
  Polynomial<4, Point> poly;
  poly[0] = Point{0.1, 0.1};
  poly[1] = Point{3, 0.8};
  poly[2] = Point{-6, 0};
  poly[3] = Point{4, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  crv.concat(polyline<4>({{1.1, 0.9}, {0.1, 0.9}, {0.1, 0.1}}));
  vector<OrientedJordanCurve<2, 4>> loops{crv};
  auto params = CutCellHelper<4>::intersectGridLine({0, 0}, {2, 2}, {0.5, 2},
                                                    loops, newtonTol());
  const Real expected = 0.5 - std::cbrt(0.025);
  REQUIRE(std::any_of(params[0].begin(), params[0].end(), [=](Real t) {
    return std::abs(t - expected) < 1e-12;
  }));
}

TEST_CASE("Given second derivatives at both ends.", "[Regression][Curve]") {
  vector<Point> pts;
  for (Real t : {0., 0.1, 0.3, 0.6, 1.}) pts.push_back({t, t * t * t});
  // interpolate by chord length, so only the end conditions are checked
  const Point start{0.5, -1}, end{-2, 3};
  auto crv = fitCurve<4>(pts, Curve<2, 4>::second, start, end);
  const auto& knots = crv.getKnots();
  const auto &head = crv.getPolys().front(), &tail = crv.getPolys().back();
  const Real h = knots.back() - knots[knots.size() - 2];
  REQUIRE(norm(head[2] * 2 - start) < 1e-12);
  REQUIRE(norm(tail[2] * 2 + tail[3] * (6 * h) - end) < 1e-12);
}

TEST_CASE("Grid line across a piece on which Newton's method is slow.",
          "[Regression][CutCell]") {
  // The same curve as in "Locate a point whose root needs a second initial
  // value". The first step from t = 0.5 is cut by a factor of 16.
  Polynomial<4, Point> poly;
  poly[0] = Point{0, 0};
  poly[1] = Point{0.9, 1};
  poly[2] = Point{-2, 0};
  poly[3] = Point{1.5, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  crv.concat(polyline<4>({{0.4, 1}, {0, 1}, {0, 0}}));
  distTol(1e-12);
  const Real tol = GENERATE(1e-15, 2e-20);
  // a single iteration does not suffice, the root is found by bisection
  const int maxIter = GENERATE(1, 20, 200);
  newtonTol(tol);
  newtonMaxIter(maxIter);
  vector<OrientedJordanCurve<2, 4>> loops{crv};
  const Point h{0.37, 0.5}, lo{-0.37, -0.5};
  auto params = CutCellHelper<4>::intersectGridLine(lo, lo + h * 4, h, loops,
                                                    newtonTol());
  YinSet<2, 4> region(std::move(loops), distTol());
  auto cells = std::get<0>(
      region.cutCell(Box<2>(0, 3), Interval<2>(lo, lo + h * 4), false));
  newtonMaxIter(20);
  newtonTol(1e-15);
  REQUIRE(std::any_of(params[0].begin(), params[0].end(), [&](Real t) {
    return t < 1 && std::abs(crv(t)[0] - 0.37) < 1e-12;
  }));
  Real total = 0;
  for (const auto& column : cells)
    for (const auto& cell : column)
      if (cell) total += cell->area();
  REQUIRE(std::abs(total - (0.9 / 2 - 2. / 3 + 1.5 / 4)) < 1e-10);
}

TEST_CASE("Newton's method after a backtracking step.", "[Regression][Root]") {
  Polynomial<4, long double> poly;
  poly[0] = -0.37L;
  poly[1] = 0.9L;
  poly[2] = -2;
  poly[3] = 1.5L;
  const Real tol = GENERATE(1e-15, 2e-20);
  REQUIRE(std::abs(poly(root(poly, 0.5, tol, 20))) < 1e-15);
}

TEST_CASE("Rose curves with four and five petals.",
          "[Regression][InterfaceGraph]") {
  distTol(1e-12);
  newtonTol(1e-15);
  const int n = GENERATE(4, 5);
  const Real a = 0.3;
  vector<Real> parts;
  for (int i = 0; i <= n; ++i) parts.push_back(M_PI / n * i);
  auto rose =
      InterfaceGraphFactory::createRoseGraph<4>({0.5, 0.5}, a, 0.01, parts, n);
  auto phases = rose.approxYinSet();
  REQUIRE(phases.size() == n + 1);
  Real deviation = 0;
  for (int i = 0; i < n; ++i) {
    REQUIRE(std::abs(phases[i].area() - M_PI * a * a / (4 * n)) < 1e-6);
    for (const auto& petal : phases[i].getBoundaryCycles()) {
      const Real lo = petal.domain().lo()[0], hi = petal.domain().hi()[0];
      for (int k = 0; k <= 1000; ++k) {
        const Point p = petal(lo + (hi - lo) * k / 1000) - Point{0.5, 0.5};
        const Real r = norm(p);
        const Real exact = std::abs(a * std::sin(n * std::atan2(p[1], p[0])));
        deviation = std::max(deviation, std::min(r, std::abs(r - exact)));
      }
    }
  }
  // the cusp at the center must not be fitted as a smooth point
  REQUIRE(deviation < 1e-4);
}

TEST_CASE("Zero-length range and self concatenation.", "[Regression][Curve]") {
  auto crv = polyline<4>({{0, 0}, {1, 0}, {1, 2}});
  REQUIRE_THROWS_AS(InterfaceGraphFactory::markCurve(crv, 0.1, 0.5, 0.5),
                    std::runtime_error);
  crv.concat(crv);
  REQUIRE(crv.getPolys().size() == 4);
  REQUIRE(crv.getKnots().back() == 6);
}
