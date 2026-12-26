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
      const vector<vector<Real>> &shares, vector<vector<YinSetPtr>> &gridSRS,
      Real tol);

  // The area of the set in each cell relative to the cell, by Green's formula
  // applied to the pieces of the boundary in the cell and in those above it. It
  // does not depend on pasting, and is not affected if the two sides of a thin
  // filament or gap have changed places.
  static vector<vector<Real>> cellShares(
      rVec lo, rVec h, Box<DIM> box,
      const vector<vector<vector<Curve<2, Order>>>> &gridCurves, bool bounded);

  // fill inner grid.
  static auto fillInner(
      rVec lo, rVec h, Box<DIM> box,
      const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
      const vector<vector<Real>> &shares, vector<vector<YinSetPtr>> &gridSRS,
      bool addInner = false);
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
OPTNONE_FUNC auto CutCellHelper<Order>::pastCells(
    rVec lo, rVec h, Box<DIM> box,
    const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
    const vector<vector<Real>> &shares, vector<vector<YinSetPtr>> &gridSRS,
    Real tol) {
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
    // The area of the loops is correct up to that of some whole cells, see
    // fillInner. Throws if a loop is not closed.
    auto isCorrect = [&]() {
      Real share = shares[i0][i1];
      for (const auto &crv : res) share -= area(crv) / (h[0] * h[1]);
      return std::abs(share - std::round(share)) <
             std::max(1e-6, 100 * distTol() / std::min(h[0], h[1]));
    };
    bool pasted = false;
    try {
      pasting.formClosedLoops(res);
      pasted = isCorrect();
    } catch (const std::runtime_error &) {
    }
    if (!pasted) {
      // The sides of thin filaments or gaps coincide up to the tolerance. Their
      // directions at the border are equal up to the rounding error, or one has
      // been taken for the duplicate of another.
      res = closedPieces;
      pastByOrder(rect, pieces, positions, res);
    }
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
vector<vector<Real>> CutCellHelper<Order>::cellShares(
    rVec lo, rVec h, Box<DIM> box,
    const vector<vector<vector<Curve<2, Order>>>> &gridCurves, bool bounded) {
  const int N0 = box.hi()[0] - box.lo()[0] + 1;
  const int N1 = box.hi()[1] - box.lo()[1] + 1;
  vector<vector<Real>> shares(N0, vector<Real>(N1));
  for (int i0 = 0; i0 < N0; ++i0) {
    // the integral of -dx over the pieces above the cell, relative to h[0]
    Real above = bounded ? 0 : 1;
    for (int i1 = N1 - 1; i1 >= 0; --i1) {
      Real inside = 0, passed = 0;
      for (const auto &crv : gridCurves[i0][i1]) {
        const auto &knots = crv.getKnots();
        const auto &polys = crv.getPolys();
        for (std::size_t i = 0; i < polys.size(); ++i) {
          auto y = getComp(polys[i], 1);
          y[0] -= lo[1] + h[1] * i1;
          inside -=
              (y * getComp(polys[i], 0).der()).prim()(knots[i + 1] - knots[i]);
        }
        passed -= crv.endpoint()[0] - crv.startpoint()[0];
      }
      shares[i0][i1] = above + inside / (h[0] * h[1]);
      above += passed / h[0];
    }
  }
  return shares;
}

template <int Order>
OPTNONE_FUNC auto CutCellHelper<Order>::fillInner(
    rVec lo, rVec h, Box<DIM> box,
    const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
    const vector<vector<Real>> &shares, vector<vector<YinSetPtr>> &gridSRS,
    bool addInner) {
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
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] == CellType::UNKNOWN)
      tags[i0][i1] = shares[i0][i1] > 0.5 ? CellType::INNER : CellType::OUTER;
  }
  // The loops obtained by pasting are correct up to the border of the cell: a
  // hole lacks it, and if the two sides of a thin filament or gap have changed
  // places by the numerical error, it is passed once too often or too rarely.
  // The area tells how many borders are to be added.
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] != CellType::BOUNDARY) continue;
    const Real pasted = gridSRS[i0][i1] == nullptr
                            ? 0
                            : gridSRS[i0][i1]->area() / (h[0] * h[1]);
    const int missing = std::lround(shares[i0][i1] - pasted);
    const Real share = pasted + missing;
    if (gridSRS[i0][i1] == nullptr || missing != 0) {
      if (share > 0 && share < 1) {
        auto localLo = lo + h * iVec{i0, i1};
        Curve<2, Order> rect = createRect<Order>(localLo, localLo + h);
        auto vecCrv = gridSRS[i0][i1]->getBoundaryCycles();
        for (int k = 0; k < std::abs(missing); ++k)
          vecCrv.push_back(missing > 0 ? rect : rect.reverse());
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
