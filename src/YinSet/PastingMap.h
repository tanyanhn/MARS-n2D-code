#ifndef SPADJORBUILDER_H
#define SPADJORBUILDER_H

#include <map>
#include <set>

#include "Core/Curve.h"
#include "Core/VecCompare.h"
#include "YinSet/OrientedJordanCurve.h"

template <int Order, typename Num = Real>
class OutEdgeSelectorByKnots {
 public:
  using rVec = Vec<Num, SpaceDim>;
  using Crv = Curve<SpaceDim, Order>;

  OutEdgeSelectorByKnots(Num _tol, const Crv& existing,
                         const std::vector<Crv>& allCrvs_)
      : tol(_tol),
        // indir(existing.midpoint() - existing.endpoint()),
        indir(normalize(existing.getComparablePoint(_tol, 1) -
                        existing.endpoint())),
        allCrvs(allCrvs_) {}

  int compare(const size_t&, const size_t&) const;
  bool operator()(const size_t&, const size_t&) const;

 protected:
  Num tol;
  // rVec standpoint;
  rVec indir;
  const std::vector<Crv>& allCrvs;
};

//==========================================================

template <int Order, typename Num = Real,
          class Selector = OutEdgeSelectorByKnots<Order, Num>>
class PastingMap {
 public:
  using rVec = Vec<Num, SpaceDim>;
  using Crv = Curve<SpaceDim, Order>;
  template <class T>
  using vector = std::vector<T>;

  PastingMap(Num _tol)
      : tol(_tol),
        graph(VecCompare<Num, SpaceDim>(tol)),
        cellGraph(VecCompare<Num, SpaceDim - 1>(tol)) {}
  void formClosedLoops(vector<OrientedJordanCurve<DIM, Order>>& outCont);
  void formCellClosedLoops(vector<OrientedJordanCurve<DIM, Order>>& outCont);
  template <class T_Crv>
  void addEdge(T_Crv&& newEdge, bool necessary = true);
  template <class T_Crv>
  void addCellEdge(T_Crv&& newEdge, Num start, Num end, bool necessary = true);
  void setPeriod(Num p) { period = p; }
  void addVertex(const rVec& newVertex) { graph.insert({newVertex, {}}); }

 protected:
  // Whether the curves are the same up to tol. Curve::equal compares only some
  // points; the area between the curves tells whether they differ elsewhere.
  bool coincide(const Crv& lhs, const Crv& rhs) const {
    if (!lhs.equal(rhs, tol)) return false;
    const auto origin = lhs.startpoint();
    // The curves are not joined to a loop, as the parameters of a curve lose
    // precision when they are shifted to those of the other.
    auto integral = [&origin](const Crv& crv) {
      Real res = 0;
      const auto& knots = crv.getKnots();
      const auto& polys = crv.getPolys();
      for (size_t i = 0; i < polys.size(); ++i) {
        auto x = getComp(polys[i], 0);
        auto y = getComp(polys[i], 1);
        x[0] -= origin[0];
        y[0] -= origin[1];
        const Real dt = knots[i + 1] - knots[i];
        res += ((x * y.der()).prim()(dt) - (y * x.der()).prim()(dt)) / 2;
      }
      return res;
    };
    return std::abs(integral(lhs) - integral(rhs)) <=
           tol * 4 * (arclength(lhs) + arclength(rhs));
  }

  using Iter = std::set<size_t>::const_iterator;
  void removeEdge(auto& outEdges, auto repo, Iter eit);
  Num tol;
  std::vector<Crv> allCrvs;
  std::map<rVec, std::set<size_t>, VecCompare<Num, SpaceDim>> graph;
  std::map<Num, std::set<size_t>, VecCompare<Num, 1>> cellGraph;
  std::set<size_t> necessaryEdge;  // for the necessary edge form loop
  bool useCellGraph = false;
  std::unordered_map<size_t, std::pair<Num, Num>> endPoints;
  Num period;
};

template <int Order, typename Num, class Selector>
template <class T_Crv>
OPTNONE_FUNC
void PastingMap<Order, Num, Selector>::addEdge(T_Crv&& newEdge, bool necessary) {
  rVec start = newEdge.startpoint();
  auto iter = graph.find(start);
  if (iter != graph.end()) {
    for (auto id : iter->second) {
      if (newEdge.equal(allCrvs[id], tol)) {
        if (necessary) {
          necessaryEdge.insert(id);
        }
        return;
      }
    }
  }
  // remove overlap reverse edge.
  auto reverseCrv = newEdge.reverse();
  iter = graph.find(reverseCrv.startpoint());
  if (iter != graph.end()) {
    for (auto id : iter->second) {
      if (reverseCrv.equal(allCrvs[id], tol)) {
        necessaryEdge.erase(id);
        iter->second.erase(id);
        if (iter->second.empty()) graph.erase(iter);
        return;
      }
    }
  }
  allCrvs.push_back(std::forward<T_Crv>(newEdge));
  size_t id = allCrvs.size() - 1;
  auto res = graph.insert(std::make_pair(start, std::set<size_t>{}));
  res.first->second.insert(id);
  if (necessary) necessaryEdge.insert(id);
}

template <int Order, typename Num, class Selector>
template <class T_Crv>
OPTNONE_FUNC
void PastingMap<Order, Num, Selector>::addCellEdge(T_Crv&& newEdgeIn, Num start, Num end, bool necessary) {
  auto newEdge = newEdgeIn;
  useCellGraph = true;
  auto iter = cellGraph.find(start);
  if (iter != cellGraph.end()) {
    for (auto id : iter->second) {
      if (coincide(newEdge, allCrvs[id])) {
        if (necessary) {
          necessaryEdge.insert(id);
        }
        return;
      }
    }
  }
  // remove overlap reverse edge.
  auto reverseCrv = newEdge.reverse();
  iter = cellGraph.find(end);
  if (iter != cellGraph.end()) {
    for (auto id : iter->second) {
      if (coincide(reverseCrv, allCrvs[id])) {
        necessaryEdge.erase(id);
        endPoints.erase(id);
        iter->second.erase(id);
        if (iter->second.empty()) cellGraph.erase(iter);
        return;
      }
    }
  }
  // deal intersect inside cell, concat intersect curve.
  if (necessary) {
    auto inCellLeft = [start, end](Num t) {
      if (start < end) return t < start || t > end;
      return t > start || t < end;
    };
    int contactId = -1;
    Real tContact = std::numeric_limits<Num>::max();
    for (auto& [rhsId, pair] : endPoints) {
      auto& [rhsStart, rhsEnd] = pair;
      // the two pieces touch on the boundary of the cell, but do not cross
      if (std::fabs(start - rhsStart) < tol || std::fabs(end - rhsEnd) < tol)
        continue;
      bool leftS = inCellLeft(rhsStart);
      bool leftE = inCellLeft(rhsEnd);
      if ((leftS && leftE) || (!leftS && !leftE)) continue;
      Real startTDist = std::fabs(start - rhsEnd);
      Real endTDist = std::fabs(end - rhsStart);
      if (startTDist < tol || endTDist < tol) continue;
      if (startTDist < endTDist && startTDist < tContact) {
        tContact = startTDist;
        contactId = rhsId;
      } else if (endTDist < tContact) {
        tContact = endTDist;
        contactId = rhsId;
      }
    }
    if (contactId != -1) {
      auto& [rhsStart, rhsEnd] = endPoints[contactId];
      Real startTDist = std::fabs(start - rhsEnd);
      Real endTDist = std::fabs(end - rhsStart);
      if (startTDist < endTDist) {
        allCrvs[contactId].concat(createLineSegment<Order>(
            allCrvs[contactId].endpoint(), newEdge.startpoint()));
        allCrvs[contactId].concat(newEdge);
        endPoints[contactId] = std::make_pair(rhsStart, end);
        return;
      }
      if (endTDist < startTDist) {
        newEdge.concat(createLineSegment<Order>(newEdge.endpoint(),
                                         allCrvs[contactId].startpoint()));
        newEdge.concat(allCrvs[contactId]);
        end = rhsEnd;
        auto contact = cellGraph.find(rhsStart);
        contact->second.erase(contactId);
        if (contact->second.empty()) cellGraph.erase(contact);
        necessaryEdge.erase(contactId);
        endPoints.erase(contactId);
      }
    }
  }

  allCrvs.push_back(std::forward<T_Crv>(newEdge));
  size_t id = allCrvs.size() - 1;
  auto res = cellGraph.insert(std::make_pair(start, std::set<size_t>{}));
  res.first->second.insert(id);
  endPoints[id] = std::make_pair(start, end);
  if (necessary) necessaryEdge.insert(id);
}

#endif  // SPADJORBUILDER_H
