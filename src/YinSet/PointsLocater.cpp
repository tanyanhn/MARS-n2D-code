#include "PointsLocater.h"

#include <algorithm>
#include <limits>

auto PointsLocater::compute(const vector<Segment<2>> &segs,
                            const vector<rVec> &pts, int defVal)
    -> vector<int> {
  vector<int> output(pts.size());

  // an exception may have left them nonempty
  backref.clear();
  event.clear();
  status.clear();
  // reserve space for the back references
  backref.resize(segs.size());

  // initialize the event queue
  // for those endpoints
  for (auto sit = segs.begin(); sit != segs.end(); ++sit) {
    int type = pt_cmp.compare(sit->p[0], sit->p[1]);
    if (type == 0) throw std::runtime_error("Segment has zero length");
    event.emplace_back(sit->p[0], type, -1, sit);
    event.emplace_back(sit->p[1], -type, -1, sit);
  }
  // for the query points
  for (auto pit = pts.begin(); pit != pts.end(); ++pit)
    event.emplace_back(*pit, -3, pit - pts.begin(), segs.end());

  // minor keyword : lower < upper < query
  auto sorter = [this](const Event &e1, const Event &e2) -> bool {
    int r = pt_cmp.compare(e1.p, e2.p);
    return (r == 0) ? (e1.type > e2.type) : (r == -1);
  };
  std::sort(event.begin(), event.end(), sorter);

  int rem = pts.size();
  for (int n = 0; rem > 0; n++) {
    const Event &evt = event[n];
    // inform the compare object
    ep = evt.p;

    if (evt.type == -1) {  // upper
      auto r = status.insert(evt.cit);
      assert(r.second);
      backref[evt.cit - segs.begin()] = r.first;
    } else if (evt.type == 1) {  // lower
      status.erase(backref[evt.cit - segs.begin()]);
    } else {  // query
      // deal with the case that query point coincides with endpoint
      if (n >= 1 && norm(event[n].p - event[n - 1].p) < tol) {
        if (event[n - 1].type == -3)  // also a query point ?
          output[event[n].outIdx] = output[event[n - 1].outIdx];
        else
          output[event[n].outIdx] = 0;
        --rem;
        continue;
      }

      // construct a dummy segment vertical segment
      rVec q = evt.p;
      vector<Segment<2>> dummy;
      dummy.emplace_back(q, rVec{q[0], q[1] - 1e3 * tol});
      auto r = status.insert(dummy.begin());

      if (!r.second) {
        output[evt.outIdx] = 0;
      } else {
        // grab a neighbouring segment
        StatusType::const_iterator i = r.first;
        StatusType::const_iterator left = status.end(), right = status.end();

        do {
          // check the left neighbour
          if (i != status.begin()) {
            left = i;
            --left;
            if ((*left)->contain(q, tol)) {
              output[evt.outIdx] = 0;
              break;
            }
          }
          // check the right neighbour
          right = i;
          ++right;
          if (right != status.end()) {
            if ((*right)->contain(q, tol)) {
              output[evt.outIdx] = 0;
              break;
            }
          }

          // no neighbouring segment
          if (left == status.end() && right == status.end()) {
            output[evt.outIdx] = defVal;  // use default value
            break;
          }
          // a neighbouring segment is found and not ON
          if (right == status.end()) {
            output[evt.outIdx] = ((*left)->area(q) > 0) ? (1) : (-1);
          } else {
            output[evt.outIdx] = ((*right)->area(q) > 0) ? (1) : (-1);
          }
        } while (false);

        status.erase(i);
      }  // end insertion success
      --rem;
    }  // end query
  }    // end for

  // early exit is highly possible, so free the resource
  backref.clear();
  event.clear();
  status.clear();
  return output;
}

template <int Order>
OPTNONE_FUNC
vector<int>
PointsLocater::operator()(const vector<OrientedJordanCurve<DIM, Order>> &ys,
                          const vector<rVec> &queries, bool bounded) {
  std::vector<int> ret;
  if (ys.empty() || queries.empty()) {
    return {};
  }
  using localReal = long double;

  // The boundary point closest to a query along the line x = q[ix].
  struct Closest {
    localReal dist = std::numeric_limits<localReal>::max();
    bool inside = false;  // location of the query told by this curve piece
    // If the point is an end of the piece, the piece leaves it to the left (-1)
    // or to the right (1); otherwise 0.
    int side = 0;
    const Polynomial<Order, rVec> *poly = nullptr;  // the piece, its length
    localReal len = 0;                              // and its range of x
    localReal lo = 0;
    localReal hi = 0;
  };
  std::vector<Closest> closest_points(queries.size());
  const int ix = 0;
  const int iy = 1;
  // VecCompare<localReal, 2> vcmp(tol);

  // The height of a piece at the abscissa x.
  auto height = [](const Closest &c, localReal x) {
    Polynomial<Order, localReal> xPoly(getComp(*c.poly, ix));
    Polynomial<Order, localReal> yPoly(getComp(*c.poly, iy));
    return yPoly(bisectMonotonic(xPoly, x, c.len));
  };
  // Two pieces have a common point at the abscissa x. They do not cross, so
  // their order next to the point is the same as that further away. They may
  // touch again: take the largest difference of some abscissas.
  auto above = [&height](const Closest &a, const Closest &b, localReal x) {
    const int side = a.side != 0 ? a.side : b.side;
    if (a.side * b.side < 0) return localReal(0);
    const localReal right = std::min(a.hi, b.hi) - x;
    const localReal left = x - std::max(a.lo, b.lo);
    const localReal range =
        side > 0 || (side == 0 && right > left) ? right : -left;
    localReal res = 0;
    for (localReal ratio : {0.5L, 0.25L, 0.75L}) {
      const localReal x1 = x + range * ratio;
      const localReal diff = height(a, x1) - height(b, x1);
      if (std::abs(diff) > std::abs(res)) res = diff;
    }
    return res;
  };

  // the candidates of closest_points refer to these pieces
  std::vector<decltype(ys[0].makeMonotonic(0))> monotonic;
  monotonic.reserve(ys.size());
  for (const auto &crv : ys) monotonic.push_back(crv.makeMonotonic(0));

  for (int curveIndex = 0; curveIndex < ys.size(); ++curveIndex) {
    const auto &[monotonicCurve, monotonicKnotsDist] = monotonic[curveIndex];
    const auto &polys = monotonicCurve.getPolys();
    // auto &knots = monotonicCurve.getKnots();
    for (int i = 0; i < polys.size(); ++i) {
      auto &poly = polys[i];
      Polynomial<Order, localReal> xPoly(getComp(poly, ix));
      Polynomial<Order, localReal> yPoly(getComp(poly, iy));
      auto p0 = poly[0];
      auto p1 = poly(monotonicKnotsDist[i]);
      const bool leftward = p0[ix] > p1[ix];
      if (leftward) std::swap(p0, p1);

      for (int j = 0; j < queries.size(); ++j) {
        const auto &q = queries[j];
        auto &pre = closest_points[j];
        localReal x = q[ix];
        if (x < p0[ix] - tol || x > p1[ix] + tol) continue;
        if (p1[ix] - p0[ix] <= tol) {
          // A vertical piece: its ends are handled by the adjacent pieces.
          if (q[iy] > std::min(p0[iy], p1[iy]) - tol &&
              q[iy] < std::max(p0[iy], p1[iy]) + tol)
            pre.dist = 0;
          continue;
        }
        // Both ends are on the same side of q, beyond the closest point.
        if (std::min(p0[iy], p1[iy]) > q[iy] + pre.dist + tol ||
            std::max(p0[iy], p1[iy]) < q[iy] - pre.dist - tol)
          continue;

        Closest cur;
        cur.poly = &poly;
        cur.len = monotonicKnotsDist[i];
        cur.lo = p0[ix];
        cur.hi = p1[ix];
        localReal brk = -1;
        if (x <= p0[ix] + tol || x >= p1[ix] - tol) {
          // An end of the piece, possibly a multiple root: no need to solve.
          cur.side = x <= p0[ix] + tol ? 1 : -1;
          brk = (cur.side == 1) == leftward ? monotonicKnotsDist[i] : 0;
        } else {
          const std::uint64_t auditCandidateId =
              scalarRootAuditObserver() == nullptr
                  ? 0
                  : nextScalarRootAuditCandidateId();
          auto solve = [&](localReal initialValue,
                           ScalarRootAuditInitialSource initialSource,
                           int attemptIndex) {
            if (scalarRootAuditObserver() == nullptr)
              return configuredRoot(
                  xPoly - x, initialValue, tol, newtonMaxIter(),
                  ScalarRootCallSite::PointLocation, 0, monotonicKnotsDist[i]);

            ScalarRootAuditMetadata metadata;
            metadata.candidateId = auditCandidateId;
            metadata.curveIndex = curveIndex;
            metadata.segmentIndex = i;
            metadata.queryIndex = j;
            metadata.coordinateIndex = ix;
            metadata.attemptIndex = attemptIndex;
            metadata.domainSource =
                ScalarRootAuditDomainSource::MonotonicCurvePiece;
            metadata.initialSource = initialSource;
            metadata.hasPrimaryTarget = true;
            metadata.primaryTarget = x;
            metadata.auxiliaryCoefficients.reserve(Order);
            for (int degree = 0; degree < Order; ++degree)
              metadata.auxiliaryCoefficients.push_back(
                  static_cast<long double>(yPoly[degree]));
            metadata.hasAuxiliaryTarget = true;
            metadata.auxiliaryTarget = q[iy];
            return configuredRoot(xPoly - x, initialValue, tol, newtonMaxIter(),
                                  ScalarRootCallSite::PointLocation, 0,
                                  monotonicKnotsDist[i], &metadata);
          };

          brk = solve(monotonicKnotsDist[i] / 2,
                      ScalarRootAuditInitialSource::SegmentMidpoint, 0);
          const localReal len = monotonicKnotsDist[i];
          auto onPiece = [&] { return brk >= 0 && brk <= len; };
          if (!onPiece())  // or not finite
            brk = brk > len
                      ? solve(len - tol,
                              ScalarRootAuditInitialSource::UpperToleranceOffset,
                              1)
                      : solve(tol,
                              ScalarRootAuditInitialSource::LowerToleranceOffset,
                              1);
          // Newton's method may fail to converge, but the piece has a root.
          if (!onPiece() || std::abs(xPoly(brk) - x) > distTol() / 4)
            brk = bisectMonotonic(xPoly, x, len);
        }
        auto y = poly(brk)[iy];
        cur.dist = norm(y - q[iy]);
        // the Yin set lies to the left of its boundary
        cur.inside = leftward == (y > q[iy]);
        bool closer = cur.dist < pre.dist;
        // Two pieces meet above or below q: take the one on the side of q.
        if (norm(cur.dist - pre.dist) < tol && pre.poly != nullptr)
          closer = above(cur, pre, x) * (y - q[iy]) < 0;
        if (closer) pre = cur;
      }
    }
  }

  ret.resize(queries.size());
  for (int i = 0; i < queries.size(); ++i) {
    auto &cp = closest_points[i];
    if (cp.dist == std::numeric_limits<localReal>::max()) {
      ret[i] = bounded ? -1 : 1;
    } else if (cp.dist > tol) {
      ret[i] = cp.inside ? 1 : -1;
    } else {
      ret[i] = 0;
    }
  }
  return ret;
}

template vector<int> PointsLocater::operator()<4>(
    const vector<OrientedJordanCurve<2, 4>> &ys, const vector<rVec> &queries,
    bool);
template vector<int> PointsLocater::operator()<2>(
    const vector<OrientedJordanCurve<2, 2>> &ys, const vector<rVec> &queries,
    bool);
