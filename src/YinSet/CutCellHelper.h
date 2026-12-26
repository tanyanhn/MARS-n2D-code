#include <tuple>

#include "YinSet/PastingMap.h"
#include "YinSet/YinSet.h"

template <int Order>
struct CutCellHelper {
  using iVec = Vec<int, 2>;
  using rVec = Vec<Real, 2>;
  using Crv = Curve<2, Order>;
  using SRS = SegmentedRealizableSpadjor<Order>::SRS;
  using YinSetPtr = YinSet<2, Order>::YinSetPtr;
  enum CellType {
    UNKNOWN = -3,
    OUTER = -1,
    BOUNDARY = 0,
    INNER = 1,
    BOUNDOUTER = -2,  // for classify include boundary bug total outer cell.
    BOUNDINNER = 2    // same as above.
  };
  static auto intersectGridLine(
      const Vec<Real, 2> &lo, const Vec<Real, 2> &hi, const Vec<Real, 2> &h,
      const std::vector<OrientedJordanCurve<2, Order>> &orientedJordanCurves,
      Real tol);

  // Keep one of the intersections of a closed curve whose parameters differ by
  // less than tol. They describe the same point, e.g. where the curve is
  // tangent to a grid line. Splitting the curve at each of them would yield a
  // tiny piece, which pastCells would take for a closed loop.
  static void mergeIntersections(const Crv &crv, set<Real> &intersections,
                                 Real tol);

  // partition the curves to vector<vector<<Curve<Dim, Order>>>
  static auto splitCurves(
      rVec lo, rVec h, std::vector<set<Real>> &intersections,
      const std::vector<OrientedJordanCurve<2, Order>> &orientedJordanCurves,
      vector<vector<vector<Curve<2, Order>>>> &gridCurves, Real tol);

  // Close the pieces of the boundary in one cell along its border rect without
  // comparing directions: from the end of a piece, given by its parameter on
  // rect, go counterclockwise to the next start that is not taken. If two
  // positions are exchanged by the numerical error, the area changes only by the
  // tiny strip between them, or by the whole cell, which fillInner corrects.
  static void pastByOrder(const Crv &rect, const vector<Crv> &pieces,
                          const vector<std::pair<Real, Real>> &positions,
                          vector<OrientedJordanCurve<2, Order>> &loops);

  // past curves in every cell.
  static auto pastCells(
      rVec lo, rVec h, Box<DIM> box,
      const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
      vector<vector<YinSetPtr>> &gridSRS, Real tol);

  // The winding numbers of the curves around the points, plus 1 if the set they
  // bound is unbounded: 1 inside and 0 outside. Unlike PointsLocater, which
  // looks at the nearest segment only, the result does not change if the two
  // sides of a thin filament or gap away from the point have changed places. A
  // point on a curve may be on any side.
  static vector<int> windingNumbers(
      const std::vector<OrientedJordanCurve<2, Order>> &orientedJordanCurves,
      const vector<rVec> &points, bool bounded);

  // fill inner grid.
  static auto fillInner(
      rVec lo, rVec h, Box<DIM> box, const SRS &srs,
      const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
      vector<vector<YinSetPtr>> &gridSRS, bool addInner = false);
};

template <int Order>
OPTNONE_FUNC
auto CutCellHelper<Order>::intersectGridLine(
    const Vec<Real, 2> &lo, const Vec<Real, 2> &hi, const Vec<Real, 2> &h,
    const std::vector<OrientedJordanCurve<2, Order>> &orientedJordanCurves,
    Real tol) {
  using std::vector;
  vector<set<Real>> intersections;

  for (int curveIndex = 0; curveIndex < orientedJordanCurves.size();
       ++curveIndex) {
    const auto &jordanCrv = orientedJordanCurves[curveIndex];
    intersections.emplace_back();
    auto &intersectionsForCurve = intersections.back();
    auto [monotonicCrv, monotonicKnotsDist] = jordanCrv.makeMonotonic(0);
    auto polys = monotonicCrv.getPolys();
    auto numPolys = polys.size();
    using localReal = long double;
    // Adjacent pieces agree at their common knot up to the rounding error. If tol
    // is smaller than that, an intersection next to the knot may be found on
    // neither of them. These knots are added below unless it is found.
    set<Real> nearKnots;
    Vec<localReal, DIM> preEnd;
    for (int k = 0; k < DIM; ++k)
      preEnd[k] = Polynomial<Order, localReal>(
          getComp(polys.back(), k))(monotonicKnotsDist.back());
    for (int i = 0; i < numPolys; ++i) {
      // lambda for xRow and yCol
      auto intersect = [tol](int curveIndex, int segmentIndex, int k,
                             localReal lo, const auto &xPoly,
                             const auto &auxiliaryPoly, localReal h,
                             localReal knotStart, localReal knotsDist,
                             auto &intersectionsForCurve, auto &nearKnots,
                             int newtonMaxIter)
OPTNONE_FUNC
      {
        localReal p0 = xPoly[0];
        localReal p1 = xPoly(knotsDist);
        bool swapped = false;
        if (p0 > p1) {
          std::swap(p0, p1);
          swapped = true;
        }
        int startRow = std::ceil((p0 - lo - tol) / h);
        int endRow = std::floor((p1 - lo + tol) / h);
        if (std::fabs(p0 - (lo + h * startRow)) <= tol) {
          auto value = knotStart + (!swapped ? 0 : knotsDist);
          intersectionsForCurve.insert(value);
          // auto p = xPoly(value);
          ++startRow;
        }
        if (std::fabs(p1 - (lo + h * endRow)) <= tol) {
          auto value = knotStart + (!swapped ? knotsDist : 0);
          intersectionsForCurve.insert(value);
          // auto p = xPoly(value);
          --endRow;
        }

        for (int r = startRow; r <= endRow; ++r) {
          localReal row = lo + r * h;
          auto solve = [&](localReal initialValue) {
            if (scalarRootAuditObserver() == nullptr)
              return configuredRoot(
                  xPoly - row, initialValue, tol, newtonMaxIter,
                  ScalarRootCallSite::GridLineSpline, 0, knotsDist);

            ScalarRootAuditMetadata metadata;
            metadata.candidateId = nextScalarRootAuditCandidateId();
            metadata.curveIndex = curveIndex;
            metadata.segmentIndex = segmentIndex;
            metadata.coordinateIndex = k;
            metadata.discreteIndex = r;
            metadata.domainSource =
                ScalarRootAuditDomainSource::MonotonicCurvePiece;
            metadata.initialSource =
                ScalarRootAuditInitialSource::SegmentMidpoint;
            metadata.hasPrimaryTarget = true;
            metadata.primaryTarget = row;
            metadata.auxiliaryCoefficients.reserve(Order);
            for (int degree = 0; degree < Order; ++degree)
              metadata.auxiliaryCoefficients.push_back(
                  static_cast<long double>(auxiliaryPoly[degree]));
            return configuredRoot(
                xPoly - row, initialValue, tol, newtonMaxIter,
                ScalarRootCallSite::GridLineSpline, 0, knotsDist, &metadata);
          };
          localReal intersection = solve(knotsDist / 2);
          // row lies between p0 and p1, hence the piece contains a root, but
          // Newton's method may fail to converge; its result is not finite if
          // the derivative vanishes at the initial value. A root outside of the
          // piece is accepted only if row is so close to p0 or p1 that it may
          // have left the piece by rounding. The residual must be well below
          // the distance distTol() / 2 allowed by pastCells.
          if (!std::isfinite(intersection) ||
              std::abs(xPoly(intersection) - row) > distTol() / 4 ||
              ((intersection <= 0 || intersection >= knotsDist) &&
               std::min(row - p0, p1 - row) > distTol()))
            intersection = bisectMonotonic(xPoly, row, knotsDist);
          if (intersection > 0 && intersection < knotsDist) {
            intersectionsForCurve.insert(intersection + knotStart);
            // auto p = xPoly(intersection);
            // auto k = (p - row);
          } else {
            nearKnots.insert(knotStart + (intersection <= 0 ? 0 : knotsDist));
          }
        }
      };

      for (int k = 0; k < DIM; ++k) {
        Polynomial<Order, localReal> xPoly(getComp(polys[i], k));
        Polynomial<Order, localReal> auxiliaryPoly(getComp(polys[i], 1 - k));
        // makeMonotonic counts the parameter from 0
        const localReal knotStart =
            jordanCrv.getKnots().front() + monotonicCrv.getKnots()[i];
        if (std::floor((preEnd[k] - lo[k]) / h[k]) !=
            std::floor((xPoly[0] - lo[k]) / h[k]))
          nearKnots.insert(knotStart);
        // The curve may turn away at a knot that is off the line by rounding.
        const localReal offset = (xPoly[0] - lo[k]) / h[k];
        if (std::abs(offset - std::round(offset)) * h[k] <= 1e-15)
          nearKnots.insert(knotStart);
        preEnd[k] = xPoly(monotonicKnotsDist[i]);
        intersect(curveIndex, i, k, lo[k], xPoly, auxiliaryPoly, h[k],
                  knotStart, monotonicKnotsDist[i], intersectionsForCurve,
                  nearKnots, newtonMaxIter());
      }
    }
    // pastCells compares endpoints with the same tolerance.
    const Real mergeTol = distTol() / 2;
    const Real front = jordanCrv.getKnots().front();
    const Real back = jordanCrv.getKnots().back();
    vector<Real> added;
    for (Real knot : nearKnots) {
      const bool found = std::any_of(
          intersectionsForCurve.begin(), intersectionsForCurve.end(),
          [&](Real t) {
            const Real dist = std::abs(t - knot);
            return std::min(dist, back - front - dist) < mergeTol;
          });
      if (!found) added.push_back(knot);
    }
    intersectionsForCurve.insert(added.begin(), added.end());
    mergeIntersections(jordanCrv, intersectionsForCurve, mergeTol);
  }

  return intersections;
}

template <int Order>
void CutCellHelper<Order>::mergeIntersections(const Crv &crv,
                                              set<Real> &intersections,
                                              Real tol) {
  for (auto it = intersections.begin(); it != intersections.end(); ++it) {
    auto next = std::next(it);
    while (next != intersections.end() && *next - *it < tol)
      next = intersections.erase(next);
  }
  // The curve is closed, so its first and last parameters are the same point.
  if (intersections.size() > 1) {
    const auto &knots = crv.getKnots();
    auto last = std::prev(intersections.end());
    if ((*intersections.begin() - knots.front()) + (knots.back() - *last) < tol)
      intersections.erase(last);
  }
}

template <int Order>
OPTNONE_FUNC
auto CutCellHelper<Order>::splitCurves(
    rVec lo, rVec h, std::vector<set<Real>> &intersections,
    const std::vector<OrientedJordanCurve<2, Order>> &orientedJordanCurves,
    vector<vector<vector<Curve<2, Order>>>> &gridCurves, Real tol) {
  // construct split curve on intersections
  for (int i = 0; i < intersections.size(); ++i) {
    auto &intersectionsForCurve = intersections[i];
    auto &crv = orientedJordanCurves[i];
    if (!crv.isClosed(distTol()))
      throw std::runtime_error("Curve must be closed.");
    // auto &polys = crv.getPolys();
    // auto &knots = crv.getKnots();

    vector<Curve<2, Order>> splitRes;
    vector<Real> splitKnots(intersectionsForCurve.begin(),
                            intersectionsForCurve.end());
    crv.split(splitKnots, splitRes, tol, true);

    for (auto &&crv : splitRes) {
      // if (crv.empty()) continue;
      // auto start = crv.startpoint();
      // auto end = crv.endpoint();
      rVec mid = crv.midpoint();
      auto id = Vec<int, 2>((mid - lo) / h);
      // If the piece runs along a grid line or touches it, the midpoint may be
      // rounded to the other side: take the knot farthest from the line.
      for (int k = 0; k < DIM; ++k) {
        const int row = std::lround((mid[k] - lo[k]) / h[k]);
        const Real line = lo[k] + h[k] * row;
        if (std::abs(mid[k] - line) > distTol() / 2) continue;
        Real offset = 0;
        for (const auto &p : crv.getKnotPoints())
          if (std::abs(p[k] - line) > std::abs(offset)) offset = p[k] - line;
        if (std::abs(offset) > distTol()) id[k] = offset > 0 ? row : row - 1;
      }
      // auto i0 = id[0];
      // auto i1 = id[1];
      // Otherwise intersections have been merged that are far from each other,
      // and the area would be wrong by many cells.
      for (const auto &p : crv.getKnotPoints())
        for (int k = 0; k < DIM; ++k)
          if (std::abs((p[k] - lo[k]) / h[k] - id[k] - 0.5) > 0.501)
            throw std::runtime_error("A piece of the curve leaves its cell.");
      gridCurves[id[0]][id[1]].emplace_back(crv);
      // for (auto v : splitKnots) {
      //   auto p = crv(v);
      //   auto id = Vec<int, 2>((p - lo) / h);
      // }
    }
  }
}

template <int Order>
void CutCellHelper<Order>::pastByOrder(
    const Crv &rect, const vector<Crv> &pieces,
    const vector<std::pair<Real, Real>> &positions,
    vector<OrientedJordanCurve<2, Order>> &loops) {
  const std::size_t num = pieces.size();
  // position, is a start, index of the piece
  vector<std::tuple<Real, bool, std::size_t>> events;
  for (std::size_t i = 0; i < num; ++i) {
    events.emplace_back(positions[i].first, true, i);
    events.emplace_back(positions[i].second, false, i);
  }
  std::sort(events.begin(), events.end());
  vector<std::size_t> next(num, num);
  vector<std::size_t> open;
  vector<int> taken(num, false);
  // the second round closes the paths that pass the first point of rect
  for (int round = 0; round < 2; ++round) {
    for (const auto &[position, isStart, i] : events) {
      if (!isStart) {
        if (round == 0) open.push_back(i);
      } else if (!taken[i] && !open.empty()) {
        next[open.back()] = i;
        open.pop_back();
        taken[i] = true;
      }
    }
  }
  const Real front = rect.getKnots().front();
  const Real back = rect.getKnots().back();
  vector<int> used(num, false);
  for (std::size_t first = 0; first < num; ++first) {
    if (used[first]) continue;
    Crv loop;
    std::size_t i = first;
    do {
      used[i] = true;
      loop.concat(pieces[i]);
      const Real from = positions[i].second;
      const Real to = positions[next[i]].first;
      if (from <= to) {
        loop.concat(rect.extract(from, to, 0, true));
      } else {
        loop.concat(rect.extract(from, back, 0, true));
        loop.concat(rect.extract(front, to, 0, true));
      }
      i = next[i];
    } while (i != first);
    loops.emplace_back(std::move(loop));
  }
}

template <int Order>
OPTNONE_FUNC
auto CutCellHelper<Order>::pastCells(
    rVec lo, rVec h, Box<DIM> box,
    const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
    vector<vector<YinSetPtr>> &gridSRS, Real tol) {
  loop_box_2(box, i0, i1) {
    gridSRS[i0][i1] = nullptr;
    if (gridCurves[i0][i1].empty()) {
      continue;
    }

    using localReal = Real;

    Vec<localReal, 2> localLo(lo + h * iVec{i0, i1});
    Vec<localReal, 2> localHi = localLo + h;
    Curve<2, Order> rect = createRect<Order>(localLo, localHi);

    vector<localReal> brks;
    localReal pre0 = 0;
    localReal pre1 = pre0 + h[0];
    localReal pre2 = pre1 + h[1];
    localReal pre3 = pre2 + h[0];
    // tol * 2 since we move point while attach cell,
    PastingMap<Order, localReal> pasting(tol * 2);
    pasting.setPeriod(pre3 + h[1]);
    vector<OrientedJordanCurve<2, Order>> res;
    vector<Crv> pieces;
    vector<std::pair<Real, Real>> positions;
    for (auto &crv : gridCurves[i0][i1]) {
      if (crv.isClosed(tol)) {
        res.emplace_back(crv);
        continue;
      }
      // Polynomial<Order, Vec<long double, DIM>> tmppoly(crv.getPolys()[22]);
      // auto tmpT = crv.getKnots()[23] - crv.getKnots()[22];
      // auto tmpP = tmppoly(tmpT);
      auto points = {crv.startpoint(), crv.endpoint()};
      for (auto p : points) {
        if (std::fabs(p[1] - localLo[1]) < tol) {
          if (std::fabs(p[0] - localLo[0]) < tol) {
            brks.push_back(pre0);
          } else if (std::fabs(p[0] - localHi[0]) < tol) {
            brks.push_back(pre1);
          } else {
            brks.push_back(pre0 + p[0] - localLo[0]);
          }
        } else if (std::fabs(p[1] - localHi[1]) < tol) {
          if (std::fabs(p[0] - localLo[0]) < tol) {
            brks.push_back(pre3);
          } else if (std::fabs(p[0] - localHi[0]) < tol) {
            brks.push_back(pre2);
          } else {
            brks.push_back(pre2 + localHi[0] - p[0]);
          }
        } else if (std::fabs(p[0] - localLo[0]) < tol) {
          brks.push_back(pre3 + localHi[1] - p[1]);
        } else if (std::fabs(p[0] - localHi[0]) < tol) {
          brks.push_back(pre1 + p[1] - localLo[1]);
        } else {
          throw std::runtime_error("endpoint can't attach to cell.");
        }
      }
      pieces.push_back(crv);
      positions.emplace_back(*(++brks.rbegin()), brks.back());
      pasting.addCellEdge(std::move(crv), *(++brks.rbegin()), brks.back(), true);
    }
    std::sort(brks.begin(), brks.end());
    std::vector<Crv> rectCrvs;
    rect.split(brks, rectCrvs, tol, true);
    for (auto &&crv : rectCrvs) {
      if (!crv.empty())
        pasting.addCellEdge(std::move(crv), crv.getKnots()[0], crv.getKnots().back(),
                            false);
    }

    const auto closedPieces = res;
    try {
      pasting.formClosedLoops(res);
      for (const auto &crv : res) area(crv);  // throws if it is not closed
    } catch (const std::runtime_error &) {
      // The two sides of a thin filament or gap end at the same point up to the
      // tolerance, and their directions there are equal up to the rounding error.
      res = closedPieces;
      pastByOrder(rect, pieces, positions, res);
    }
    // If the two sides have changed places at both ends, the border is passed
    // once too often. The set in a cell is not larger than the cell.
    Real total = 0;
    for (const auto &crv : res) total += area(crv);
    const Real cell = h[0] * h[1];
    for (; total > cell * (1 + 1e-9); total -= cell)
      res.emplace_back(rect.reverse());
    if (res.empty()) continue;
    vector<OrientedJordanCurve<2, Order>> vecCrv;
    for (auto &&crv : res) {
      auto vol = area(crv);
      // TODO(ytan) newtonTol too small add extra miner holes, and add cell
      // inner. distTol too big to ignore small area.
      if (vol > newtonTol() || vol < -newtonTol())
        vecCrv.emplace_back(std::move(crv));
    }
    if (vecCrv.empty()) continue;
    // tol * 2 same as pasting(tol * 2).
    auto yinsetPtr = std::make_shared<YinSet<2, Order>>(SRS(vecCrv), distTol());
    // if (!yinsetPtr->isBounded()) {
    //   vecCrv.push_back(rect);
    //   yinsetPtr =
    //       std::make_shared<YinSet<2, Order>>(SRS(std::move(vecCrv)),
    //       distTol());
    // }
    gridSRS[i0][i1] = yinsetPtr;
  }
}

template <int Order>
vector<int> CutCellHelper<Order>::windingNumbers(
    const std::vector<OrientedJordanCurve<2, Order>> &orientedJordanCurves,
    const vector<rVec> &points, bool bounded) {
  // points sorted by their first coordinate
  vector<std::pair<Real, std::size_t>> byX;
  for (std::size_t i = 0; i < points.size(); ++i)
    byX.emplace_back(points[i][0], i);
  std::sort(byX.begin(), byX.end());
  // the winding number is the signed number of crossings below the point
  vector<int> winding(points.size(), bounded ? 0 : 1);
  for (const auto &jordanCrv : orientedJordanCurves) {
    const auto [crv, dists] = jordanCrv.makeMonotonic(0);
    const auto &polys = crv.getPolys();
    for (std::size_t i = 0; i < polys.size(); ++i) {
      const rVec p0 = polys[i][0];
      // the start of the next piece, so that no crossing is lost or repeated
      const rVec p1 = polys[(i + 1) % polys.size()][0];
      if (p0[0] == p1[0]) continue;
      const int sign = p0[0] < p1[0] ? 1 : -1;
      const Real left = std::min(p0[0], p1[0]);
      const Real right = std::max(p0[0], p1[0]);
      const Real low = std::min(p0[1], p1[1]);
      const Real high = std::max(p0[1], p1[1]);
      auto it = std::lower_bound(byX.begin(), byX.end(),
                                 std::make_pair(left, std::size_t(0)));
      for (; it != byX.end() && it->first < right; ++it) {
        const Real y = points[it->second][1];
        if (y <= low) continue;
        if (y < high) {
          const Polynomial<Order, long double> xPoly(getComp(polys[i], 0));
          const Polynomial<Order, long double> yPoly(getComp(polys[i], 1));
          const long double t =
              bisectMonotonic(xPoly, (long double)it->first, dists[i]);
          if (y <= yPoly(t)) continue;
        }
        winding[it->second] += sign;
      }
    }
  }
  return winding;
}

template <int Order>
OPTNONE_FUNC
auto CutCellHelper<Order>::fillInner(
    rVec lo, rVec h, Box<DIM> box, const SRS &srs,
    const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
    vector<vector<YinSetPtr>> &gridSRS, bool addInner) {
  const int N0 = box.hi()[0] - box.lo()[0] + 1;
  const int N1 = box.hi()[1] - box.lo()[1] + 1;
  vector<vector<int>> tags(N0, vector<int>(N1, CellType::UNKNOWN));
  loop_box_2(box, i0, i1) {
    const auto &boundaryPtr = gridCurves[i0][i1];
    if (!boundaryPtr.empty()) {
      tags[i0][i1] = CellType::BOUNDARY;
    } else {
      tags[i0][i1] = CellType::UNKNOWN;
    }
  }
  auto iLo = box.lo();
  auto iHi = box.hi();
  vector<iVec> queue;
  std::function<void(CellType)> dfsMark = [&queue, &tags, iLo,
                                           iHi](CellType tag) {
    while (!queue.empty()) {
      iVec cur = queue.back();
      queue.pop_back();
      tags[cur[0]][cur[1]] = tag;
      if (cur[0] > iLo[0] && tags[cur[0] - 1][cur[1]] == CellType::UNKNOWN) {
        queue.push_back(iVec{cur[0] - 1, cur[1]});
      }
      if (cur[0] < iHi[0] && tags[cur[0] + 1][cur[1]] == CellType::UNKNOWN) {
        queue.push_back(iVec{cur[0] + 1, cur[1]});
      }
      if (cur[1] > iLo[1] && tags[cur[0]][cur[1] - 1] == CellType::UNKNOWN) {
        queue.push_back(iVec{cur[0], cur[1] - 1});
      }
      if (cur[1] < iHi[1] && tags[cur[0]][cur[1] + 1] == CellType::UNKNOWN) {
        queue.push_back(iVec{cur[0], cur[1] + 1});
      }
    }
  };

  bool bounded = srs.isBounded(0);
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] == CellType::UNKNOWN) {
      queue.push_back(iVec{i0, i1});
      rVec mid = lo + h * iVec{i0, i1} + h * 0.5;
      const bool inner = windingNumbers(srs.getOrientedJordanCurvesRef(), {mid},
                                        bounded)[0] > 0;
      while (!queue.empty())
        dfsMark(inner ? CellType::INNER : CellType::OUTER);
    }
  }
  // The loops obtained by pasting are correct up to the border of the cell: a
  // hole lacks it, and if the two sides of a thin filament or gap have changed
  // places by the numerical error, it is passed once too often or too rarely.
  // At any point of the cell, the winding number of the boundary minus that of
  // the loops is the number of borders to be added. Only a point between two
  // sides that have changed places yields another number, so take the median
  // over some points, no two of which have a common coordinate. The number can
  // only differ from the obvious one if the area is close to that of no or a
  // whole cell.
  constexpr int numSamples = 9;
  auto shareOf = [&](int i0, int i1) -> Real {
    return gridSRS[i0][i1] == nullptr ? 0
                                      : gridSRS[i0][i1]->area() / (h[0] * h[1]);
  };
  vector<iVec> doubtful;
  vector<rVec> samples;
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] != CellType::BOUNDARY) continue;
    const Real share = shareOf(i0, i1);
    if (std::abs(share) > 0.1 && share < 0.9) continue;
    doubtful.push_back(iVec{i0, i1});
    for (int k = 0; k < numSamples; ++k)
      samples.push_back(lo + h * (iVec{i0, i1} +
                                  rVec{k + 0.5, k * 4 % numSamples + 0.5} /
                                      Real(numSamples)));
  }
  const auto expected =
      windingNumbers(srs.getOrientedJordanCurvesRef(), samples, bounded);
  vector<vector<int>> missing(N0, vector<int>(N1, 0));
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] == CellType::BOUNDARY && shareOf(i0, i1) < -0.1)
      missing[i0][i1] = 1;
  }
  for (std::size_t i = 0; i < doubtful.size(); ++i) {
    const auto [i0, i1] = std::make_pair(doubtful[i][0], doubtful[i][1]);
    const auto first = numSamples * i;
    vector<int> diff(expected.begin() + first,
                     expected.begin() + first + numSamples);
    if (gridSRS[i0][i1] != nullptr) {
      const auto pasted =
          windingNumbers(gridSRS[i0][i1]->getBoundaryCycles(),
                         vector<rVec>(samples.begin() + first,
                                      samples.begin() + first + numSamples),
                         true);
      for (int k = 0; k < numSamples; ++k) diff[k] -= pasted[k];
    }
    std::nth_element(diff.begin(), diff.begin() + numSamples / 2, diff.end());
    missing[i0][i1] = diff[numSamples / 2];
  }
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] != CellType::BOUNDARY) continue;
    const Real share = shareOf(i0, i1) + missing[i0][i1];
    if (gridSRS[i0][i1] == nullptr || missing[i0][i1] != 0) {
      if (share > 0 && share < 1) {
        auto localLo = lo + h * iVec{i0, i1};
        Curve<2, Order> rect = createRect<Order>(localLo, localLo + h);
        auto vecCrv = gridSRS[i0][i1]->getBoundaryCycles();
        for (int k = 0; k < std::abs(missing[i0][i1]); ++k)
          vecCrv.push_back(missing[i0][i1] > 0 ? rect : rect.reverse());
        gridSRS[i0][i1] = std::make_shared<YinSet<2, Order>>(
            SRS(std::move(vecCrv)), distTol());
      } else {
        gridSRS[i0][i1] = nullptr;
        tags[i0][i1] = share >= 1 ? CellType::BOUNDINNER : CellType::BOUNDOUTER;
      }
    }
  }
  if (addInner) {
    loop_box_2(box, i0, i1) {
      if (tags[i0][i1] == CellType::INNER ||
          tags[i0][i1] == CellType::BOUNDINNER) {
        auto localLo = lo + h * iVec{i0, i1};
        auto localHi = localLo + h;
        Curve<2, Order> rect = createRect<Order>(localLo, localHi);
        vector<OrientedJordanCurve<2, Order>> vecCrv = {rect};
        gridSRS[i0][i1] =
            (std::make_shared<YinSet<2, Order>>(SRS(vecCrv), distTol()));
      }
    }
  }

  return tags;
}
