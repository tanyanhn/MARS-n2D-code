#include "YinSet/PastingMap.h"
#include "YinSet/PointsLocater.h"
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

  // past curves in every cell.
  static auto pastCells(
      rVec lo, rVec h, Box<DIM> box,
      const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
      vector<vector<YinSetPtr>> &gridSRS, Real tol);

  // fill inner grid.
  static auto fillInner(
      rVec lo, rVec h, Box<DIM> box, const SRS &srs,
      const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
      vector<vector<YinSetPtr>> &gridSRS, Real tol, bool addInner = false);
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
    for (int i = 0; i < numPolys; ++i) {
      // lambda for xRow and yCol
      auto intersect = [tol](int curveIndex, int segmentIndex, int k,
                             localReal lo, const auto &xPoly,
                             const auto &auxiliaryPoly, localReal h,
                             localReal knotStart, localReal knotsDist,
                             auto &intersectionsForCurve,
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
        // An end may miss the line by the rounding error of double. If tol is
        // smaller than that, the root below may be rounded to the end and lost.
        const localReal endTol = std::max<localReal>(
            tol, 2e-16L * std::max({localReal(1), std::abs(p0), std::abs(p1)}));
        int startRow = std::ceil((p0 - lo - endTol) / h);
        int endRow = std::floor((p1 - lo + endTol) / h);
        if (std::fabs(p0 - (lo + h * startRow)) <= endTol) {
          auto value = knotStart + (!swapped ? 0 : knotsDist);
          intersectionsForCurve.insert(value);
          // auto p = xPoly(value);
          ++startRow;
        }
        if (std::fabs(p1 - (lo + h * endRow)) <= endTol) {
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
          // piece is dropped only if row is so close to p0 or p1 that it may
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
          }
        }
      };

      for (int k = 0; k < DIM; ++k) {
        Polynomial<Order, localReal> xPoly(getComp(polys[i], k));
        Polynomial<Order, localReal> auxiliaryPoly(getComp(polys[i], 1 - k));
        intersect(curveIndex, i, k, lo[k], xPoly, auxiliaryPoly, h[k],
                  // makeMonotonic counts the parameter from 0
                  jordanCrv.getKnots().front() + monotonicCrv.getKnots()[i],
                  monotonicKnotsDist[i],
                  intersectionsForCurve, newtonMaxIter());
      }
    }
    // pastCells compares endpoints with the same tolerance.
    mergeIntersections(jordanCrv, intersectionsForCurve, distTol() / 2);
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
      // auto i0 = id[0];
      // auto i1 = id[1];
      gridCurves[id[0]][id[1]].emplace_back(crv);
      // for (auto v : splitKnots) {
      //   auto p = crv(v);
      //   auto id = Vec<int, 2>((p - lo) / h);
      // }
    }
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

    pasting.formClosedLoops(res);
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
OPTNONE_FUNC
auto CutCellHelper<Order>::fillInner(
    rVec lo, rVec h, Box<DIM> box, const SRS &srs,
    const vector<vector<vector<Curve<2, Order>>>> &gridCurves,
    vector<vector<YinSetPtr>> &gridSRS, Real tol, bool addInner) {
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
      int tag = PointsLocater(tol).operator()(srs.getOrientedJordanCurvesRef(),
                                              {mid}, bounded)[0];
      while (!queue.empty()) dfsMark(CellType(tag));
    }
  }
  // If the two sides of a thin filament have changed places by the numerical
  // error, pasting gives the cell without a slit instead of the filament. Then
  // the center and the corners are outside, unlike those of a nearly full cell.
  vector<iVec> nearlyFull;
  vector<rVec> queries;
  loop_box_2(box, i0, i1) {
    if (gridSRS[i0][i1] != nullptr &&
        gridSRS[i0][i1]->area() > 0.9 * h[0] * h[1]) {
      nearlyFull.push_back(iVec{i0, i1});
      for (const auto &shift : {rVec{0.5, 0.5}, rVec{0, 0}, rVec{1, 0},
                                rVec{1, 1}, rVec{0, 1}})
        queries.push_back(lo + h * (shift + iVec{i0, i1}));
    }
  }
  const auto located = PointsLocater(tol).operator()(
      srs.getOrientedJordanCurvesRef(), queries, bounded);
  for (std::size_t i = 0; i < nearlyFull.size(); ++i) {
    const auto first = located.begin() + 5 * i;
    if (std::count(first, first + 5, CellType::OUTER) == 5)
      gridSRS[nearlyFull[i][0]][nearlyFull[i][1]] = nullptr;
  }
  loop_box_2(box, i0, i1) {
    if (tags[i0][i1] == CellType::BOUNDARY && gridSRS[i0][i1] == nullptr) {
      rVec mid = lo + h * iVec{i0, i1} + h * 0.5;
      int tag = PointsLocater(tol).operator()(srs.getOrientedJordanCurvesRef(),
                                              {mid}, bounded)[0];
      if (tag == CellType::INNER) {
        tags[i0][i1] = CellType::BOUNDINNER;
      } else if (tag == CellType::OUTER) {
        tags[i0][i1] = CellType::BOUNDOUTER;
      } else {
        // may be result of makeMonotonic(to)::translate(), have to enlarge
        // distTol.
        throw std::runtime_error("Boundary cell must be inner or outer.");
      }
    }
    auto localLo = lo + h * iVec{i0, i1};
    auto localHi = localLo + h;
    Curve<2, Order> rect = createRect<Order>(localLo, localHi);
    if (gridSRS[i0][i1] != nullptr) {
      auto vol = gridSRS[i0][i1]->area();
      bool addRect = vol < -1e-8;
      // a tiny area, or a negative one too small to be decided by its sign
      if (std::abs(vol) < distTol() || (vol < 0 && !addRect)) {
        rVec mid = lo + h * iVec{i0, i1} + h * 0.5;
        int tag = PointsLocater(tol).operator()(
            srs.getOrientedJordanCurvesRef(), {mid}, bounded)[0];
        addRect = (tag == CellType::INNER);
      }
      if (addRect) {
        auto vecCrv = gridSRS[i0][i1]->getBoundaryCycles();
        vecCrv.push_back(rect);
        gridSRS[i0][i1] = std::make_shared<YinSet<2, Order>>(
            SRS(std::move(vecCrv)), distTol());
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
