#include "TestYinSetsBooleanOps.H"

#include <fstream>

#include "Core/dirConfig.h"
#include "YinSet/SegmentedRealizableSpadjor.h"
#include "YinSet/YinSet.h"
using std::ifstream;
using std::ofstream;

void TestYinSetsBooleanOps::doTest(const string &name1, const string &name2,
                                   Real tol, const rVec &ofs,
                                   const string &answer) {
  auto file1 = std::string(ROOT_DIR) + "/test/" + name1;
  auto file2 = std::string(ROOT_DIR) + "/test/" + name2;
  auto file3 = std::string(ROOT_DIR) + "/test/" + answer;
  ifstream input1(file1, std::ios::binary);
  ifstream input2(file2, std::ios::binary);
  ifstream input3(file3, std::ios::binary);
  CPPUNIT_ASSERT_MESSAGE("cannot open " + file1, input1.good());
  CPPUNIT_ASSERT_MESSAGE("cannot open " + file2, input2.good());
  CPPUNIT_ASSERT_MESSAGE("cannot open " + file3, input3.good());

  const int Dim = 2;
  const int Order = 2;
  SegmentedRealizableSpadjor<Order> srs1(input1);
  SegmentedRealizableSpadjor<Order> srs2(input2);
  if (norm(ofs, 0) != 0.0) srs2 = srs2.translate(ofs);
  YinSet<Dim, Order> ys3(input3, tol);
  YinSet<Dim, Order> ys4(meet(srs1, srs2, tol), tol);
  if (get_dbglevel() >= 2) {
    ofstream of(std::string(ROOT_DIR) + "/test/results/resultYinSet.dat",
                std::ios_base::binary);
    ys4.dump(of);
  }
  CPPUNIT_ASSERT(ys3.equal(ys4, tol));
}

void TestYinSetsBooleanOps::testEqual() {
  const Real tol = 1e-10;
  auto rect = [tol](const rVec &lo, const rVec &hi) {
    std::vector<OrientedJordanCurve<2, 2>> curves{
        OrientedJordanCurve<2, 2>(createRect<2>(lo, hi))};
    return YinSet<2, 2>(SegmentedRealizableSpadjor<2>(curves), tol);
  };
  auto unitSquare = rect({0, 0}, {1, 1});
  auto upperHalf = rect({0, 0.5}, {1, 1});
  CPPUNIT_ASSERT(unitSquare.equal(unitSquare, tol));
  // Same topmost vertex and number of vertices, different sets.
  CPPUNIT_ASSERT(!unitSquare.equal(upperHalf, tol));
  CPPUNIT_ASSERT(!upperHalf.equal(unitSquare, tol));
}
