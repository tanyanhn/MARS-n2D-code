// Regression tests of degenerate input: empty sets, zero lengths, coinciding
// points. Each case failed or crashed before the code it covers was corrected.
#include <random>
#include <sstream>

#include "InterfaceTracking/ComputeError.h"
#include "InterfaceTracking/ERK.h"
#include "InterfaceTracking/VectorFactory.h"
#include "Marsn2D/HLGeneratorFactory.h"
#include "Marsn2D/MARSn2D.h"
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

// Total area of the intersections with the N * N cells of the unit square.
Real cutArea(const YinSet<2, 4>& yinset, int N) {
  auto cells = std::get<0>(yinset.cutCell(
      Box<2>(0, N - 1), Interval<2>{Point{0, 0}, Point{1, 1}}, true));
  Real total = 0;
  for (const auto& column : cells)
    for (const auto& cell : column)
      if (cell) total += cell->area();
  return total;
}

// Restores the parameters of the root finding.
struct RootParameters {
  Real tol = newtonTol();
  int maxIter = newtonMaxIter();
  ScalarRootStrategy strategy = scalarRootStrategy();
  ~RootParameters() {
    newtonTol(tol);
    newtonMaxIter(maxIter);
    setScalarRootStrategy(strategy);
  }
};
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

TEST_CASE("Locate a point above or below a contact of two curves.",
          "[Regression][Locate]") {
  const Real c = GENERATE(0.5, -0.5);
  const bool cutLower = GENERATE(false, true);
  const bool cutUpper = GENERATE(false, true);
  const bool swapped = GENERATE(false, true);
  // graph of y = 0.7 x + a x^2 from x0 to x1
  auto arc = [](Real a, Real x0, Real x1) {
    const Real d = x1 - x0;
    Polynomial<4, Point> poly;
    poly[0] = Point{x0, 0.7 * x0 + a * x0 * x0};
    poly[1] = Point{d, 0.7 * d + 2 * a * x0 * d};
    poly[2] = Point{0, a * d * d};
    poly[3] = Point{0, 0};
    return Curve<2, 4>(vector<Real>{0, 1}, vector<Polynomial<4, Point>>{poly});
  };
  auto graph = [&arc](Real a, Real x0, Real x1, bool cut) {
    if (!cut) return arc(a, x0, x1);
    auto res = arc(a, x0, 0);
    res.concat(arc(a, 0, x1));
    return res;
  };
  // Two curves are tangent at the origin, which is a knot or not.
  auto lower = graph(-1, 1, -1, cutLower);
  lower.concat(polyline<4>({{-1, -1.7}, {-1, -3}, {1, -3}, {1, -0.3}}));
  auto upper = graph(c, -1, 1, cutUpper);
  upper.concat(
      polyline<4>({{1, 0.7 + c}, {1, 3}, {-1, 3}, {-1, -0.7 + c}}));
  vector<OrientedJordanCurve<2, 4>> loops{lower, upper};
  if (swapped) std::swap(loops[0], loops[1]);
  REQUIRE(PointsLocater(1e-10)(loops, {{0, 0.5}, {0, -0.5}, {0, 0}}, true) ==
          vector<int>{1, 1, 0});
}

TEST_CASE("Locate a point above a contact of two curves touching again.",
          "[Regression][Locate]") {
  // The curves touch at the origin and at x = 1/2, since the difference of the
  // heights is (u (u - 1/2))^2 for x = u / 2 + u^2 and u = 1 - t.
  Polynomial<4, Point> down, up;
  down[0] = Point{1.5, 3.5};
  down[1] = Point{-2.5, -8.5};
  down[2] = Point{1, 7};
  down[3] = Point{0, -2};
  up[0] = Point{0, 0};
  up[1] = Point{1, 1};
  up[2] = Point{0, 1};
  up[3] = Point{0, 0};
  Curve<2, 4> lower(vector<Real>{0, 1}, vector<Polynomial<4, Point>>{down});
  lower.concat(polyline<4>({{0, 0}, {0, -1}, {1.5, -1}, {1.5, 3.5}}));
  Curve<2, 4> upper(vector<Real>{0, 1}, vector<Polynomial<4, Point>>{up});
  upper.concat(polyline<4>({{1, 2}, {1, 4}, {-1, 4}, {-1, 0}, {0, 0}}));
  vector<OrientedJordanCurve<2, 4>> loops{lower, upper};
  if (GENERATE(false, true)) std::swap(loops[0], loops[1]);
  REQUIRE(PointsLocater(1e-10)(loops, {{0, 0.25}}, true) == vector<int>{1});
}

TEST_CASE("Locate a point by a curve with a large speed.",
          "[Regression][Locate]") {
  const Real tol = 1e-12;
  Polynomial<4, Point> side;  // from (0, 0) to (1, 1) in the time 1 / 16
  side[0] = Point{0, 0};
  side[1] = Point{16, 16};
  side[2] = Point{0, 0};
  side[3] = Point{0, 0};
  Curve<2, 4> crv(vector<Real>{0, 1. / 16},
                  vector<Polynomial<4, Point>>{side});
  crv.concat(polyline<4>({{1, 1}, {0, 1}, {0, 0}}));
  vector<OrientedJordanCurve<2, 4>> loops{crv};
  REQUIRE(PointsLocater(tol)(loops, {{8 * tol, 4 * tol}, {4 * tol, 8 * tol}},
                             true) == vector<int>{-1, 1});
}

TEST_CASE("Intersection of segments with different lengths.",
          "[Regression][SegmentsIntersector]") {
  const Real tol = 1e-6;
  Segment<2> shorter(Point{0, 0}, Point{0.01, 0});
  Point p, q;
  // the distance of the longer segment is beyond or within the tolerance
  for (auto [y, number] : {std::pair<Real, int>{5e-5, 0}, {5e-7, 1}}) {
    Segment<2> longer(Point{0.005, y}, Point{0.005, 1 + y});
    REQUIRE((int)intersect(shorter, longer, p, q, tol) == number);
    REQUIRE((int)intersect(longer, shorter, p, q, tol) == number);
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
  auto& self = kinks;
  kinks = self;
  REQUIRE(kinks.contain(vertex));
  REQUIRE(!kinks.contain(Sim{std::initializer_list<int>{3, 4}}));
  REQUIRE(kinks.erase(vertex) == 1);
  REQUIRE(!kinks.contain(vertex));
  REQUIRE(vertex == Sim{std::initializer_list<int>{3}});
  REQUIRE(!(vertex == Sim{std::initializer_list<int>{3, 4}}));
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

TEST_CASE("Hasse diagram of a curve beyond its knots.",
          "[Regression][Hasse]") {
  // x = 4 t (1 - t), y = t encloses the hole, but both knots have x = 0
  Polynomial<4, Point> poly;
  poly[0] = Point{0, 0};
  poly[1] = Point{4, 1};
  poly[2] = Point{-4, 0};
  poly[3] = Point{0, 0};
  Curve<2, 4> outer;
  outer.concat(poly, 1.);
  outer.concat(polyline<4>({{0, 1}, {0, 0}}));
  auto hole = createRect<4>({0.2, 0.4}, {0.4, 0.6}).reverse();
  for (const auto& curves : {vector<Curve<2, 4>>{outer, hole}, {hole, outer}}) {
    auto yinset = makeYinSet<4>(curves, 1e-10);
    REQUIRE(yinset.isBounded());
    REQUIRE(yinset.getBettiNumber(0) == 1);
    REQUIRE(yinset.getBettiNumber(1) == 1);
  }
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

TEST_CASE("Cell with a small region or hole at its center.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  const Real r = GENERATE(1. / 32, 1e-5, 1e-7, 1e-8);
  const bool hole = GENERATE(false, true);
  const bool addInner = GENERATE(false, true);
  auto square = [](Real r) {
    return createRect<4>({0.5 - r, 0.5 - r}, {0.5 + r, 0.5 + r});
  };
  // The outer boundary of the hole lies in the cell or in other cells.
  const Real outer = GENERATE(31. / 64, 1.25);
  if (!hole && outer > 1) return;
  auto yinset = hole ? makeYinSet<4>({square(outer), square(r).reverse()}, 1e-12)
                     : makeYinSet<4>({square(r)}, 1e-12);
  auto [cells, boundary, tags] = yinset.cutCell(
      Box<2>(0, 2), Interval<2>{Point{-1, -1}, Point{2, 2}}, addInner);
  const Real side = hole ? std::min(2 * outer, 1.) : 0;
  const Real exact = side * side + (hole ? -4 : 4) * r * r;
  const Real got = cells[1][1]       ? cells[1][1]->area()
                   : tags[1][1] == 2 ? 1
                                     : 0;
  REQUIRE(std::abs(got - exact) < 1e-12);
}

TEST_CASE("Pasting after the cancellation of an edge.",
          "[Regression][PastingMap]") {
  PastingMap<4> pasting(1e-10);
  pasting.setPeriod(4);
  auto line = [](const vector<Point>& pts) { return polyline<4>(pts); };
  pasting.addCellEdge(line({{0.5, 0}, {0.5, 1}}), 0.5, 2.5, true);
  pasting.addCellEdge(line({{0.5, 1}, {0.5, 0}}), 2.5, 0.5, true);
  pasting.addCellEdge(line({{0.75, 1}, {0, 0.5}}), 2.25, 3.5, true);
  pasting.addCellEdge(line({{0, 0.5}, {0, 0}, {1, 0}, {1, 1}, {0.75, 1}}), 3.5,
                      2.25, false);
  vector<OrientedJordanCurve<2, 4>> loops;
  pasting.formClosedLoops(loops);
  REQUIRE(loops.size() == 1);
  REQUIRE(std::abs(area(loops[0]) - 0.8125) < 1e-12);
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
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  newtonTol(1e-15);
  // With one iteration, the first result is outside of the piece.
  newtonMaxIter(GENERATE(1, 20));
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

TEST_CASE("Hasse diagram of a curve next to a cusp.", "[Regression][Hasse]") {
  // The cusp at the origin is formed by y = -x^2 and y = x^2. The middle of
  // the first piece of the second curve is right above it.
  auto arc = [](Point p0, Point p1, Point p2) {
    Polynomial<4, Point> poly;
    poly[0] = p0;
    poly[1] = p1;
    poly[2] = p2;
    poly[3] = Point{0, 0};
    return Curve<2, 4>(vector<Real>{0, 1}, vector<Polynomial<4, Point>>{poly});
  };
  auto curve = arc({0, 0}, {1, 0}, {0, -1});
  curve.concat(polyline<4>({{1, -1},
                            {2, -1},
                            {2, 2},
                            {-1, 2},
                            {-1, 1.5},
                            {1, 1.5},
                            {1, 1}}));
  curve.concat(arc({1, 1}, {-1, -2}, {0, 1}));
  auto yinset =
      makeYinSet<4>({curve, createRect<4>({-.125, .5}, {.125, .75})}, 1e-10);
  REQUIRE(yinset.getBettiNumber(0) == 2);
  REQUIRE(yinset.getBettiNumber(1) == 0);
}

TEST_CASE("Cut cells by a polygon with vertices next to grid lines.",
          "[Regression][CutCell]") {
  RootParameters parameters;
  newtonTol(GENERATE(2e-20, 2e-16));
  // Some vertices miss the grid lines by some rounding errors of double. An edge
  // of the second polygon runs along a grid line.
  const vector<vector<Point>> polygons{{{0.87499999999999989, 0.13059894162760305},
                                        {0.62219348528917107, 0.75},
                                        {0.12499999999999996, 0.75},
                                        {0.33570805907688367, 0.37499999999999994},
                                        {0.87499999999999989, 0.13059894162760305}},
                                       {{0.77159516155924357, 0.50000000000000011},
                                        {0.24737944631514425, 0.75000000000000033},
                                        {0.25, 0.59805796775596609},
                                        {0.1977582586751635, 0.375},
                                        {0.36048648383353776, 0.37499999999999994},
                                        {0.61760668224451365, 0.25},
                                        {0.64438491356664751, 0.34778621371783791},
                                        {0.77159516155924357, 0.50000000000000011}}};
  auto yinset = makeYinSet<4>({polyline<4>(polygons[GENERATE(0, 1)])}, 1e-12);
  REQUIRE(std::abs(cutArea(yinset, 8) - yinset.area()) < 1e-11);
}

TEST_CASE("Cut cells by a filament or gap whose sides have changed places.",
          "[Regression][CutCell]") {
  const bool gap = GENERATE(false, true);
  const Real width = GENERATE(1e-9, 1e-7, 1e-5);
  const Real x = 0.32, d = 1e-3, e = width / 2;
  // The sides are in the wrong order for 0.36 < y < 0.52, hence throughout the
  // cell (2, 3).
  vector<Point> pts{{x, 0.06},
                    {x + d, 0.1},
                    {x + d, 0.3},
                    {x - e, 0.36},
                    {x - e, 0.52},
                    {x + d, 0.6},
                    {x + d, 0.9},
                    {x, 0.94},
                    {x - d, 0.9},
                    {x - d, 0.6},
                    {x + e, 0.52},
                    {x + e, 0.36},
                    {x - d, 0.3},
                    {x - d, 0.1},
                    {x, 0.06}};
  if (GENERATE(false, true)) {  // a horizontal band
    for (auto& p : pts) std::swap(p[0], p[1]);
    std::reverse(pts.begin(), pts.end());
  }
  auto band = polyline<4>(pts);
  vector<Curve<2, 4>> loops{band};
  if (gap) loops = {createRect<4>({0.03, 0.03}, {0.97, 0.97}), band.reverse()};
  auto yinset = makeYinSet<4>(loops, 1e-12);
  REQUIRE(std::abs(cutArea(yinset, 8) - yinset.area()) < width);
}

TEST_CASE("Cut cells by a filament or gap about as thin as the tolerance.",
          "[Regression][CutCell]") {
  distTol(1e-11);
  newtonTol(2e-16);
  const bool gap = GENERATE(false, true);
  // another boundary of the same phase in the cell (9, 19): none, across the
  // border of the cell, inside
  const int other = GENERATE(0, 1, 2);
  // Widths at the left and the right border of the cell. The sides have changed
  // places where the width is negative.
  using Widths = std::pair<Real, Real>;
  const auto [left, right] = GENERATE(
      Widths{1.9e-11, 2.3e-12}, Widths{5e-12, 5e-12}, Widths{-5e-12, -5e-12},
      Widths{-2e-11, -2e-11}, Widths{-2e-11, 2e-11}, Widths{2e-11, -2e-11},
      Widths{-1e-6, 1e-6}, Widths{1e-6, -1e-6});
  const int N = 32;
  const Real a = 9.0 / N, b = 10.0 / N, y = 0.623, slope = 1.3e-5 / N;
  const Real z = y + slope;
  vector<Curve<2, 4>> loops{polyline<4>({{a - 0.02, y - 0.01},
                                         {a, y},
                                         {b, z},
                                         {b + 0.02, z - 0.01},
                                         {b + 0.02, z + 0.01},
                                         {b, z + right},
                                         {a, y + left},
                                         {a - 0.02, y + 0.01},
                                         {a - 0.02, y - 0.01}})};
  const Real c = 19.0 / N;
  if (other == 1)
    loops.push_back(polyline<4>({{b - 0.004, c - 0.02},
                                 {b + 0.01, c - 0.02},
                                 {b + 0.01, c + 0.006},
                                 {b, c + 0.002},
                                 {b - 0.004, c},
                                 {b - 0.004, c - 0.02}}));
  if (other == 2)
    loops.push_back(polyline<4>({{a + 0.01, c + 0.01},
                                 {a + 0.015, c + 0.01},
                                 {a + 0.015, c + 0.015},
                                 {a + 0.01, c + 0.01}}));
  if (gap) {
    for (auto& loop : loops) loop = loop.reverse();
    loops.push_back(createRect<4>({0.03, 0.03}, {0.97, 0.97}));
  }
  Real exact = 0;
  for (const auto& loop : loops) exact += area(loop);
  REQUIRE(std::abs(cutArea(makeYinSet<4>(loops, distTol()), N) - exact) < 1e-7);
}

TEST_CASE("Cut cells by two parallel filaments or gaps.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  const bool gap = GENERATE(false, true);
  const Real width = GENERATE(1e-6, 0.02, 0.06);
  const int N = 8;
  // Each band passes four of the nine points of the cell (3, 3) at which
  // fillInner compares the winding numbers. The width is relative to the cell.
  auto at = [&](Real c, Real x) {
    return Point{(3 + x) / N, (3 + (c - x) / 2) / N};
  };
  vector<Curve<2, 4>> loops;
  for (Real c : {10.5 / 9, 19.5 / 9}) {
    const Real a = -0.7, b = 1.7, e = width * std::sqrt(5.0) / 2;
    loops.push_back(polyline<4>({at(c - e, a), at(c - e, b), at(c + e, b),
                                 at(c + e, a), at(c - e, a)}));
  }
  if (gap) {
    for (auto& loop : loops) loop = loop.reverse();
    loops.push_back(createRect<4>({0.01, 0.01}, {0.99, 0.99}));
  }
  Real exact = 0;
  for (const auto& loop : loops) exact += area(loop);
  REQUIRE(std::abs(cutArea(makeYinSet<4>(loops, distTol()), N) - exact) <
          1e-11);
}

TEST_CASE("Cut cells by a zigzag between two points of a grid line.",
          "[Regression][CutCell]") {
  distTol(1e-10);
  newtonTol(2e-16);
  // The zigzag starts, ends and has its middle on y = 0.5, like the piece of
  // the border of the cell between its ends.
  vector<Point> pts{{0.46, 0.5}};
  for (int k = 1; k <= 12; ++k)
    pts.push_back({0.46 - 0.015 * k, k % 2     ? 0.53
                                     : k == 12 ? 0.5
                                               : 0.5 + 1e-11});
  pts.insert(pts.end(), {{0.28, 0.45}, {0.46, 0.45}, {0.46, 0.5}});
  auto yinset = makeYinSet<4>({polyline<4>(pts)}, distTol());
  REQUIRE(std::abs(cutArea(yinset, 4) - yinset.area()) < 1e-9);
}

TEST_CASE("Cut cells by line segments with a vertex next to a grid line.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  // The sides cross the left and the right border of the cell (2, 2), and the
  // tip is just below the upper one, next to the middle of the border between
  // the crossings.
  auto tent = polyline<2>(
      {{0.375, 0.375}, {0.875, 0.375}, {0.625, 0.75 - 1e-13}, {0.375, 0.375}});
  vector<Curve<2, 2>> loops{tent};
  if (GENERATE(false, true))
    loops = {createRect<2>({0.05, 0.05}, {0.95, 0.95}), tent.reverse()};
  auto yinset = makeYinSet<2>(loops, distTol());
  auto cells = std::get<0>(yinset.cutCell(
      Box<2>(0, 3), Interval<2>{Point{0, 0}, Point{1, 1}}, true));
  Real total = 0;
  for (const auto& column : cells)
    for (const auto& cell : column)
      if (cell) total += cell->area();
  REQUIRE(std::abs(total - yinset.area()) < 1e-11);
}

TEST_CASE("Cut cells by a curve with tiny parameters.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(2e-16);
  const vector<Point> pts{{0.1875, 0.1875},
                          {0.8125, 0.1875},
                          {0.8125, 0.8125},
                          {0.1875, 0.8125},
                          {0.1875, 0.1875}};
  auto square = [&pts](Real dt) {
    Curve<2, 4> crv;
    for (int i = 0; i < 4; ++i) {
      Polynomial<4, Point> poly;
      poly[0] = pts[i];
      poly[1] = (pts[i + 1] - pts[i]) / dt;
      poly[2] = poly[3] = Point{0, 0};
      crv.concat(poly, dt);
    }
    return makeYinSet<4>({crv}, distTol());
  };
  REQUIRE(std::abs(cutArea(square(0.625), 8) - 0.390625) < 1e-12);
  // The parameters of the intersections differ by less than distTol() / 2.
  REQUIRE_THROWS_AS(cutArea(square(0x1p-46), 8), std::runtime_error);
}

TEST_CASE("Cut cells by five thin bands.", "[Regression][CutCell]") {
  // The left and the right end of the lower side of the bands. Five points
  // (k + 0.5, 4 k % 9 + 0.5) / 36 of the cell (1, 1) are on them up to
  // rounding.
  const vector<std::pair<Real, Real>> sides{
      {0.26591666666666669, 0.25861666666666666},
      {0.37736666666666668, 0.37026666666666669},
      {0.48902777777777778, 0.48152777777777778},
      {0.35051111111111111, 0.34311111111111109},
      {0.46208333333333335, 0.45458333333333339}};
  distTol(1e-12);
  newtonTol(1e-15);
  // With the last width, the bands vanish within the tolerance.
  const Real width = GENERATE(1e-3, 1e-6, 2.5e-13);
  const bool gap = GENERATE(false, true);
  vector<Curve<2, 4>> loops;
  for (auto [left, right] : sides) {
    auto band = polyline<4>({{0.125, left},
                             {0.625, right},
                             {0.625, right + width},
                             {0.125, left + width},
                             {0.125, left}});
    loops.push_back(gap ? band.reverse() : band);
  }
  if (gap) loops.push_back(createRect<4>({0.03, 0.03}, {0.97, 0.97}));
  Real exact = 0;
  for (const auto& loop : loops) exact += area(loop);
  REQUIRE(std::abs(cutArea(makeYinSet<4>(loops, distTol()), 4) - exact) <
          1e-11);
}

TEST_CASE("Cut cells by a curve along a grid line with small parameters.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  const vector<Point> pts{
      {0.3, 0.5}, {0.45, 0.5}, {0.45, 0.59}, {0.3, 0.59}, {0.3, 0.5}};
  const Real dt = GENERATE(1e-1, 1e-7);
  Curve<2, 4> crv;
  for (int i = 0; i < 4; ++i) {
    Polynomial<4, Point> poly;
    poly[0] = pts[i];
    poly[1] = (pts[i + 1] - pts[i]) / dt;
    poly[2] = poly[3] = Point{0, 0};
    crv.concat(poly, dt);
  }
  REQUIRE(std::abs(cutArea(makeYinSet<4>({crv}, distTol()), 4) - 0.0135) <
          1e-12);
}

TEST_CASE("Cut cells by several gaps within the tolerance of each other.",
          "[Regression][CutCell]") {
  const Real tol = GENERATE(1e-10, 1e-12);
  distTol(tol);
  newtonTol(1e-15);
  auto slit = [](Real c, Real width) {
    auto at = [](Real x, Real s) { return Point{x, 0.31 + 0.4 * x + s}; };
    return polyline<4>({at(0.3, c), at(0.3, c + width), at(0.8, c + width),
                        at(0.8, c), at(0.3, c)});
  };
  const vector<Curve<2, 4>> loops{slit(0, 2 * tol), slit(2.3 * tol, 0.3 * tol),
                                  createRect<4>({0.02, 0.02}, {0.98, 0.98})};
  Real exact = 0;
  for (const auto& loop : loops) exact += area(loop);
  REQUIRE(std::abs(cutArea(makeYinSet<4>(loops, tol), 8) - exact) < 10 * tol);
}

TEST_CASE("Cut cells by rings within the tolerance of each other.",
          "[Regression][CutCell]") {
  // Pasting starts from an edge that is no longer found at its start.
  distTol(1e-9);
  newtonTol(1e-15);
  const int num = GENERATE(12, 24, 48);
  const Real gap = GENERATE(3e-10, 4e-10, 7e-10);
  vector<Curve<2, 4>> loops;
  Real exact = 0;
  for (int k = 0; k < 5; ++k) {
    vector<Point> pts;
    for (int i = 0; i <= num; ++i) {
      const Real t = 2 * M_PI * (i % num) / num - 1.25;
      pts.push_back(Point{0.5, 0.5} +
                    Point{std::cos(t), std::sin(t)} * (0.23 - k * gap));
    }
    auto ring = polyline<4>(pts);
    loops.push_back(k % 2 ? ring.reverse() : ring);
    exact += area(loops.back());
  }
  REQUIRE(std::abs(cutArea(makeYinSet<4>(loops, distTol()), 32) - exact) <
          1e-7);
}

TEST_CASE("Inner cells next to a gap whose sides have changed places.",
          "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  // The first cell without boundary is (1, 1). The segment nearest to its
  // center is on the gap, whose sides are in the wrong order there.
  const Real y = 0.3, d = 1e-3, e = 1e-8;
  auto gap = polyline<4>({{0.13, y},
                          {0.14, y + d},
                          {0.16, y - e},
                          {0.22, y - e},
                          {0.26, y + d},
                          {0.6, y},
                          {0.26, y - d},
                          {0.22, y + e},
                          {0.16, y + e},
                          {0.14, y - d},
                          {0.13, y}});
  vector<Curve<2, 4>> loops{createRect<4>({0.03, 0.03}, {0.97, 0.97}), gap};
  const Real exact = area(loops[0]) + area(gap);
  REQUIRE(area(gap) < 0);
  REQUIRE(std::abs(cutArea(makeYinSet<4>(loops, distTol()), 8) - exact) < 1e-7);
}

TEST_CASE("Corner of a curve a few tolerances from a grid node.",
          "[Regression][CutCell]") {
  const Real tol = GENERATE(1e-14, 1e-12, 1e-10);
  distTol(tol);
  newtonTol(tol < 1e-13 ? 2e-20 : 2e-16);
  const Real r = GENERATE(0.1, 1.0, 3.0);
  std::mt19937 engine(1);
  auto uniform = [&engine](Real lo, Real hi) {
    return std::uniform_real_distribution<Real>(lo, hi)(engine);
  };
  for (int i = 0; i < 1000; ++i) {
    const Real alpha = uniform(0, 2 * M_PI);
    const Real beta = alpha + uniform(0.2, 2.9);
    const Point tip{0.6 + r * tol * uniform(-1, 1),
                    0.6 + r * tol * uniform(-1, 1)};
    const Point p = tip + Point{std::cos(alpha), std::sin(alpha)} * 0.31;
    const Point q = tip + Point{std::cos(beta), std::sin(beta)} * 0.27;
    // no side is nearly parallel to a grid line
    const Real angles[] = {alpha, beta, std::atan2(q[1] - p[1], q[0] - p[0])};
    if (std::any_of(std::begin(angles), std::end(angles), [](Real angle) {
          return std::abs(std::sin(2 * angle)) < 0.2;
        }))
      continue;
    auto yinset = makeYinSet<4>({polyline<4>({tip, p, q, tip})}, tol);
    INFO("sample " << i);
    REQUIRE(std::abs(cutArea(yinset, 5) - yinset.area()) < 1e-9);
  }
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

TEST_CASE("Locate a point whose root is not reached by Newton's method.",
          "[Regression][Locate]") {
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  newtonTol(1e-15);
  newtonMaxIter(5);
  distTol(1e-12);
  // x = t^3 + 1e-10 t: the steps from t = 0.5 reduce t by about one third.
  Polynomial<4, Point> poly;
  poly[0] = Point{0, 0};
  poly[1] = Point{1e-10, 1};
  poly[2] = Point{0, 0};
  poly[3] = Point{1, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  crv.concat(polyline<4>({{1 + 1e-10, 1}, {0, 1}, {0, 0}}));
  vector<OrientedJordanCurve<2, 4>> loops{crv};
  // the boundary is at y = 0.01 for x = 1e-6
  REQUIRE(PointsLocater(1e-12)(loops, {{1e-6, 0.011}, {1e-6, 0.009}}, true) ==
          vector<int>{1, -1});
}

TEST_CASE("Monotonic pieces of a curve shorter than the tolerance.",
          "[Regression][Curve]") {
  const Real len = 1. / 1024;
  Polynomial<4, Point> poly;  // (t^2, (t - len)^2)
  poly[0] = Point{0, len * len};
  poly[1] = Point{0, -2 * len};
  poly[2] = Point{1, 1};
  poly[3] = Point{0, 0};
  Curve<2, 4> crv(vector<Real>{0, len}, vector<Polynomial<4, Point>>{poly});
  for (Real tol : {0., len / 2, len, 2 * len}) {
    auto [pieces, lengths] = crv.makeMonotonic(tol);
    REQUIRE(lengths.size() == 1);
    REQUIRE(lengths[0] == len);
  }
}

TEST_CASE("Monotonic pieces at a multiple root of the derivative.",
          "[Regression][Curve]") {
  Polynomial<4, Point> poly;
  poly[0] = Point{0.1, 0.1};
  poly[1] = Point{3, 0.8};
  poly[2] = Point{-6, 0};
  poly[3] = Point{4, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  const auto& [monotonic, lengths] = crv.makeMonotonic(0);
  REQUIRE(lengths.size() == 2);
  for (auto length : lengths) REQUIRE(length == 0.5);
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
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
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
  REQUIRE(std::any_of(params[0].begin(), params[0].end(), [&](Real t) {
    return t < 1 && std::abs(crv(t)[0] - 0.37) < 1e-12;
  }));
  Real total = 0;
  for (const auto& column : cells)
    for (const auto& cell : column)
      if (cell) total += cell->area();
  REQUIRE(std::abs(total - (0.9 / 2 - 2. / 3 + 1.5 / 4)) < 1e-10);
}

TEST_CASE("Grid line with a residual close to the tolerance.",
          "[Regression][CutCell]") {
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  distTol(1e-12);
  newtonTol(1e-15);
  newtonMaxIter(1);
  // x = 0.125 + t^2: one step from t = 0.5 leaves a residual of 6.4e-13.
  Polynomial<4, Point> poly;
  poly[0] = Point{0.125, 0.25};
  poly[1] = Point{0, 0.5};
  poly[2] = Point{1, 0};
  poly[3] = Point{0, 0};
  Curve<2, 4> crv;
  crv.concat(poly, 1.);
  crv.concat(polyline<4>({{1.125, 0.75}, {0.125, 0.75}, {0.125, 0.25}}));
  auto region = makeYinSet<4>({crv}, distTol());
  const Point lo{0, 0}, h{0.3750008, 1};
  auto cells = std::get<0>(
      region.cutCell(Box<2>(0, 3), Interval<2>(lo, lo + h * 4), false));
  Real total = 0;
  for (const auto& column : cells)
    for (const auto& cell : column)
      if (cell) total += cell->area();
  REQUIRE(std::abs(total - region.area()) < 1e-11);
}

TEST_CASE("Boolean operations with nearly horizontal edges.",
          "[Regression][YinSet]") {
  const Real tol = 1e-10;
  const Real e = GENERATE(0., 1e-16, 1e-13);
  auto make = [&](vector<Point> pts) {
    pts.push_back(pts.front());
    return makeYinSet<2>({fitCurve<2>(pts)}, tol);
  };
  auto a = make({{0, -e}, {1, 0}, {0, 1}});
  auto b = make({{.5, 0}, {1.5, 1}, {.5, 1 - e}});
  REQUIRE(std::abs(intersect(a, b, tol).area() - 0.0625) < 1e-9);
  REQUIRE(std::abs(intersect(b, a, tol).area() - 0.0625) < 1e-9);
  auto c = make({{0, 0}, {1, -e}, {1, 1}});
  auto d = make({{.5, -.5}, {1.5, .5 + e}, {.5, .5 - e}});
  REQUIRE(std::abs(intersect(c, d, tol).area() - 0.25) < 1e-9);
  // the points are located wrongly if they are compared by the exact slope
  auto f = make({{0.49999999999999989, 1.0000000000000999},
                 {1, -1e-16},
                 {0.625, 1}});
  auto g = make({{0, -1e-16},
                 {0.5, 0.125},
                 {0.9999999999999, 1},
                 {0, 0.99999999999999989}});
  REQUIRE(std::abs(intersect(f, g, tol).area() - 0.0423742138365) < 1e-9);
  REQUIRE(std::abs(intersect(g, f, tol).area() - 0.0423742138365) < 1e-9);
}

TEST_CASE("Cell centers above and below the knots of the boundary.",
          "[Regression][CutCell]") {
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  distTol(1e-10);
  newtonTol(GENERATE(1e-15, 2e-16, 2e-20));
  // the knots have the same abscissae as the cell centers
  vector<Point> pts{{0, 7},   {1, 7},   {2, 8},   {3, 8},  {3, 9},
                    {2, 9},   {1, 9},   {0, 8},   {0, 7}};
  for (auto& p : pts) p = Point{(p[0] + .5) / 10, p[1] / 10};
  auto region = makeYinSet<4>({polyline<4>(pts)}, distTol());
  REQUIRE(std::abs(cutArea(region, 10) - region.area()) < 1e-12);
}

TEST_CASE("Boundary that leaves a grid line at a node.",
          "[Regression][CutCell]") {
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  distTol(1e-12);
  newtonTol(GENERATE(1e-15, 2e-16, 2e-20));
  // triangles with vertices at nodes, one curved edge and one along a line
  for (int N : {10, 20})
    for (int i : {2, 3, 4})
      for (int j : {2, 3, 4})
        for (int right : {0, 1})
          for (Real u : {-0.1, -0.03, 0.05, 0.11})
            for (Real w : {-0.07, 0.03, 0.1}) {
              const Point a{i / (Real)N, j / (Real)N};
              const Point b{(i + 1) / (Real)N, j / (Real)N};
              const Point c{(i + right) / (Real)N, (j + 1) / (Real)N};
              // Bezier control points at distances u and w from the chord
              const Point d = b - a, n{-d[1], d[0]};
              const Real len = norm(d);  // the end is off b by rounding
              const Point p1 = a + d / 3 + n * u, p2 = a + d * 2 / 3 + n * w;
              Polynomial<4, Point> poly;
              poly[0] = a;
              poly[1] = (p1 - a) * 3 / len;
              poly[2] = (p2 - p1 * 2 + a) * 3 / (len * len);
              poly[3] = (b - p2 * 3 + p1 * 3 - a) / (len * len * len);
              Curve<2, 4> crv;
              crv.concat(poly, len);
              crv.concat(polyline<4>({b, c, a}));
              auto region = makeYinSet<4>({crv}, distTol());
              CAPTURE(N, i, j, right, u, w);
              Real total = 0;
              REQUIRE_NOTHROW(total = cutArea(region, N));
              REQUIRE(std::abs(total - region.area()) < 1e-11);
            }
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

TEST_CASE("Outer phase of rose curves.", "[Regression][InterfaceGraph]") {
  distTol(1e-12);
  newtonTol(1e-15);
  const int n = GENERATE(3, 4, 5, 6, 7);
  // the center is a grid node, or lies inside of a cell
  const Real center = GENERATE(0.5, 0.5123);
  vector<Real> parts;
  for (int i = 0; i <= n; ++i) parts.push_back(M_PI / n * i);
  auto outer = InterfaceGraphFactory::createRoseGraph<4>(
                   {center, center}, 0.3, 0.01, parts, n)
                   .approxYinSet()
                   .back();
  REQUIRE(outer.getBoundaryCycles().size() == n);
  for (int N : {8, 32})
    REQUIRE(std::abs(cutArea(outer, N) - 1 - outer.area()) < 1e-12);
}

TEST_CASE("Two corners of a phase at a grid node.", "[Regression][CutCell]") {
  distTol(1e-12);
  newtonTol(1e-15);
  // three triangles removed from the plane meet at the node (0.5, 0.5); two of
  // them lie in the same cell
  vector<Curve<2, 4>> holes{
      polyline<4>({{.5, .5}, {.8, .56}, {.8, .65}, {.5, .5}}).reverse(),
      polyline<4>({{.5, .5}, {.65, .8}, {.56, .8}, {.5, .5}}).reverse(),
      polyline<4>({{.5, .5}, {.2, .35}, {.35, .2}, {.5, .5}}).reverse()};
  // the result must not depend on the order in which the pieces are pasted
  if (GENERATE(false, true)) std::swap(holes[0], holes[1]);
  auto region = makeYinSet<4>(holes, distTol());
  REQUIRE(std::abs(cutArea(region, 4) - 1 - region.area()) < 1e-12);
}

TEST_CASE("Distance of the marks on a rose curve.",
          "[Regression][InterfaceGraph]") {
  const int n = GENERATE(3, 5, 16, 19);
  const Real hL = GENERATE(0.5, 0.35, 0.1);
  auto rose = InterfaceGraphFactory::createRoseGraph<4>(
      {0, 0}, 1, hL, {0, M_PI / n, 2 * M_PI / n}, n);
  for (auto [edge, marks] : rose.accessEdges())
    for (size_t i = 1; i < marks->size(); ++i)
      REQUIRE(norm((*marks)[i] - (*marks)[i - 1]) <= hL + 1e-12);
}

TEST_CASE("Zero-length range and self concatenation.", "[Regression][Curve]") {
  auto crv = polyline<4>({{0, 0}, {1, 0}, {1, 2}});
  REQUIRE_THROWS_AS(InterfaceGraphFactory::markCurve(crv, 0.1, 0.5, 0.5),
                    std::runtime_error);
  crv.concat(crv);
  REQUIRE(crv.getPolys().size() == 4);
  REQUIRE(crv.getKnots().back() == 6);
}

TEST_CASE("Boundary next to a grid node with a small distance tolerance.",
          "[Regression][CutCell]") {
  struct DistTol {
    Real old = distTol();
    ~DistTol() { distTol(old); }
  } restore;
  RootParameters guard;
  setScalarRootStrategy(ScalarRootStrategy::LegacyNewton);
  newtonMaxIter(20);
  distTol(1e-14);
  newtonTol(GENERATE(2e-16, 2e-20));
  // Vertices of a triangle and the distances u, w of the Bezier control points
  // of the edge that starts there from its chord. A vertex is off a grid line
  // by rounding, so a piece starts with a tiny part of the previous edge.
  struct Knot {
    Point p;
    Real u, w;
  };
  const vector<Knot> triangles[] = {
      {{{0.4, 0.6}, 0, 0},
       {{0.6, 0.39999999999999974}, 0, 0},
       {{0.59, 0.5}, 0, 0}},
      {{{0.6, 0.6}, 0, 0},
       {{0.5, 0.5}, 0, 0},
       {{0.6, 0.39999999999999974}, 0.0183363, 0.00207138}}};
  const auto& knots = triangles[GENERATE(0, 1)];
  Curve<2, 4> crv;
  for (int i = 0; i < 3; ++i) {
    const Point a = knots[i].p, b = knots[(i + 1) % 3].p;
    const Point d = b - a, n{-d[1], d[0]};
    const Real len = norm(d);
    const Point p1 = a + d / 3 + n * knots[i].u;
    const Point p2 = a + d * 2 / 3 + n * knots[i].w;
    Polynomial<4, Point> poly;
    poly[0] = a;
    poly[1] = (p1 - a) * 3 / len;
    poly[2] = (p2 - p1 * 2 + a) * 3 / (len * len);
    poly[3] = (b - p2 * 3 + p1 * 3 - a) / (len * len * len);
    crv.concat(poly, len);
  }
  auto region = makeYinSet<4>({crv}, distTol());
  REQUIRE(region.area() > 0.008);
  REQUIRE(std::abs(cutArea(region, 5) - region.area()) < 1e-12);
}

TEST_CASE("Area of a small curve with a gap far from the origin.",
          "[Regression][Curve]") {
  // The error is the gap times the size of the curve, not the coordinates.
  const Real gap = 1e-11, size = 1. / 64;
  for (Real width : {size / 2, size * 2}) {
    const Point a{0.75, 0.75}, b = a + Point{width, 0},
                c = a + Point{width, size}, d = a + Point{0, size};
    auto crv = polyline<4>({a, b, c});
    crv.concat(polyline<4>({c + Point{gap, gap}, d, a}).getPolys()[0], width);
    crv.concat(polyline<4>({d, a}).getPolys()[0], size);
    REQUIRE(std::abs(area(crv, 1e-10) - width * size) < 1e-12);
  }
}

TEST_CASE("Closed edge smaller than the lower bound of the chords.",
          "[Regression][InterfaceGraph]") {
  struct Translation : VectorFunction<2> {
    const rVec operator()(const rVec&, Real) const override {
      return rVec{1, 0};
    }
    void operator()(const Array&, Real, Array& out) const override {
      out.row(0).setOnes();
      out.row(1).setZero();
    }
  };
  distTol(1e-12);
  newtonTol(1e-15);
  // The disk of radius 0.02 moves from x = 0.2 to x = 0.7.
  auto track = [](Real hL) {
    auto disk = InterfaceGraphFactory::createDiskGraph<4>(
        Point{0.2, 0.5}, Point{0.02, 0.02}, 0.004, {});
    MARSn2D<4, VectorFunction>::PlotConfig plot;
    plot.opStride = 1;
    MARSn2D<4, VectorFunction> mars(
        std::make_shared<ERK<2, RK::ClassicRK4, VectorFunction>>(), hL, 0.1,
        {}, true);
    mars.trackInterface(Translation(), disk, 0, 0.1, 0.5, plot);
    const Curve<2, 4> circle = disk.approxYinSet()[0].getBoundaryCycles()[0];
    return boundingBox(circle);
  };
  REQUIRE(std::abs(track(0.01).lo()[0] - 0.68) < 1e-3);
#ifdef NDEBUG  // otherwise the check of the marks ends the program
  // two coincident marks remain, which do not determine a curve
  REQUIRE_THROWS_AS(track(0.5), std::runtime_error);
#endif
}

TEST_CASE("Copy a parameter wrapper.", "[Regression][VectorFactory]") {
  ParamWrapper params(0.5, 3);
  ParamWrapper copy = params;
  REQUIRE(copy.unwrap<double, int>() == std::make_tuple(0.5, 3));
}
