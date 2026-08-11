#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

#include "Core/Polynomial.h"
#include "Core/RootFinding.h"
#include "testHeader.h"

namespace {
struct CandidateKey {
  int query = -1;
  int candidate = -1;
};

bool sameCandidate(const CandidateKey& lhs, const CandidateKey& rhs) {
  return lhs.query == rhs.query && lhs.candidate == rhs.candidate;
}

enum class CandidateIsolationClass {
  IsolatedSignChange,
  IsolatedEvenContact,
  AmbiguousCluster,
  NonIsolatedDegeneracy
};

struct RootCandidateCertificate {
  CandidateKey key;
  Real lower = std::numeric_limits<Real>::quiet_NaN();
  Real upper = std::numeric_limits<Real>::quiet_NaN();
  CandidateIsolationClass isolation = CandidateIsolationClass::AmbiguousCluster;
};

enum class CandidateAcceptanceStatus {
  Accepted,
  InvalidCertificate,
  WrongCandidate,
  AmbiguousCandidate,
  NonIsolatedGeometry,
  ScalarFailure,
  OutsideCandidateInterval,
  ScalarResidualTooLarge,
  GeometryResidualTooLarge
};

struct CandidateAcceptanceResult {
  CandidateAcceptanceStatus status =
      CandidateAcceptanceStatus::InvalidCertificate;

  [[nodiscard]] bool accepted() const noexcept {
    return status == CandidateAcceptanceStatus::Accepted;
  }
};

bool validCertificate(const RootCandidateCertificate& certificate) {
  return certificate.key.query >= 0 && certificate.key.candidate >= 0 &&
         std::isfinite(certificate.lower) && std::isfinite(certificate.upper) &&
         certificate.lower < certificate.upper;
}

CandidateAcceptanceResult assessCandidateRoot(
    const ScalarRootResult& scalarResult,
    const RootCandidateCertificate& certificate,
    const CandidateKey& requestedCandidate, Real scalarResidualTolerance,
    Real geometricResidual, Real geometricTolerance, Real parameterSlack = 0) {
  if (!validCertificate(certificate) ||
      !std::isfinite(scalarResidualTolerance) || scalarResidualTolerance < 0 ||
      !std::isfinite(geometricTolerance) || geometricTolerance < 0 ||
      !std::isfinite(parameterSlack) || parameterSlack < 0)
    return {CandidateAcceptanceStatus::InvalidCertificate};
  if (!sameCandidate(certificate.key, requestedCandidate))
    return {CandidateAcceptanceStatus::WrongCandidate};
  if (certificate.isolation == CandidateIsolationClass::AmbiguousCluster)
    return {CandidateAcceptanceStatus::AmbiguousCandidate};
  if (certificate.isolation == CandidateIsolationClass::NonIsolatedDegeneracy)
    return {CandidateAcceptanceStatus::NonIsolatedGeometry};
  if (!scalarResult.converged() || !std::isfinite(scalarResult.x) ||
      !std::isfinite(scalarResult.fx))
    return {CandidateAcceptanceStatus::ScalarFailure};
  if (scalarResult.x < certificate.lower - parameterSlack ||
      scalarResult.x > certificate.upper + parameterSlack)
    return {CandidateAcceptanceStatus::OutsideCandidateInterval};
  if (std::abs(scalarResult.fx) > scalarResidualTolerance)
    return {CandidateAcceptanceStatus::ScalarResidualTooLarge};
  if (!std::isfinite(geometricResidual) ||
      std::abs(geometricResidual) > geometricTolerance)
    return {CandidateAcceptanceStatus::GeometryResidualTooLarge};
  return {CandidateAcceptanceStatus::Accepted};
}

ScalarRootOptions optionsForCandidate(
    const RootCandidateCertificate& certificate, Real residualTolerance,
    int maxIterations = 200) {
  ScalarRootOptions options;
  options.residualTolerance = residualTolerance;
  options.maxIterations = maxIterations;
  options.enforceDomain = true;
  options.lowerBound = certificate.lower;
  options.upperBound = certificate.upper;
  return options;
}

enum class FunctionValueProposalKind { SignChange, Valley, Ambiguous };

struct FunctionValueProposal {
  Real lower = std::numeric_limits<Real>::quiet_NaN();
  Real upper = std::numeric_limits<Real>::quiet_NaN();
  FunctionValueProposalKind kind = FunctionValueProposalKind::Ambiguous;
};

template <class Function>
std::vector<FunctionValueProposal> sampleFunctionValueProposals(
    const Function& function, Real lower, Real upper, int gridCells) {
  REQUIRE(lower < upper);
  REQUIRE(gridCells >= 4);
  std::vector<Real> parameters(gridCells + 1);
  std::vector<Real> values(gridCells + 1);
  std::vector<Real> absoluteValues(gridCells + 1);
  const Real step = (upper - lower) / gridCells;
  for (int index = 0; index <= gridCells; ++index) {
    parameters[index] = lower + index * step;
    values[index] = function(parameters[index]);
    absoluteValues[index] = std::abs(values[index]);
  }

  std::vector<bool> signChanges(gridCells, false);
  std::vector<FunctionValueProposal> proposals;
  for (int index = 0; index < gridCells; ++index) {
    signChanges[index] =
        std::signbit(values[index]) != std::signbit(values[index + 1]);
    if (signChanges[index]) {
      proposals.push_back(
          FunctionValueProposal{parameters[index], parameters[index + 1],
                                FunctionValueProposalKind::SignChange});
    }
  }

  for (int index = 1; index < gridCells; ++index) {
    const bool adjacentSignChange =
        signChanges[index - 1] || signChanges[index];
    if (!adjacentSignChange &&
        absoluteValues[index] < absoluteValues[index - 1] &&
        absoluteValues[index] < absoluteValues[index + 1]) {
      proposals.push_back(
          FunctionValueProposal{parameters[index - 1], parameters[index + 1],
                                FunctionValueProposalKind::Valley});
    }
  }
  return proposals;
}

template <class Function>
FunctionValueProposal refineFunctionValueProposal(
    const Function& function, FunctionValueProposal proposal, int gridCells,
    int refinementRounds) {
  REQUIRE(gridCells >= 4);
  REQUIRE(refinementRounds >= 0);
  for (int refinement = 0; refinement < refinementRounds; ++refinement) {
    const auto children = sampleFunctionValueProposals(
        function, proposal.lower, proposal.upper, gridCells);
    if (children.empty()) return proposal;
    if (children.size() > 1) {
      proposal.kind = FunctionValueProposalKind::Ambiguous;
      return proposal;
    }
    proposal = children.front();
  }
  return proposal;
}

template <class Function>
std::vector<FunctionValueProposal> adaptiveFunctionValueProposals(
    const Function& function, Real lower, Real upper, int gridCells = 8,
    int refinementRounds = 4) {
  auto proposals =
      sampleFunctionValueProposals(function, lower, upper, gridCells);
  for (auto& proposal : proposals) {
    proposal = refineFunctionValueProposal(function, proposal, gridCells,
                                           refinementRounds);
  }
  return proposals;
}

struct OracleRoot {
  Real parameter = std::numeric_limits<Real>::quiet_NaN();
  CandidateIsolationClass isolation =
      CandidateIsolationClass::IsolatedSignChange;
};

struct CubicRootOracle {
  bool nonIsolated = false;
  std::vector<OracleRoot> roots;
};

struct CubicOracleOptions {
  Real coefficientTolerance = 1e-14;
  Real residualTolerance = 1e-14;
  Real duplicateRootTolerance = 1e-9;
};

Real bisectMonotoneRoot(const Polynomial<4, Real>& polynomial, Real lower,
                        Real upper) {
  Real lowerValue = polynomial(lower);
  const Real upperValue = polynomial(upper);
  REQUIRE(std::signbit(lowerValue) != std::signbit(upperValue));
  for (int iteration = 0; iteration < 100; ++iteration) {
    const Real middle = lower + (upper - lower) / 2;
    const Real middleValue = polynomial(middle);
    if (middleValue == 0) return middle;
    if (std::signbit(lowerValue) != std::signbit(middleValue)) {
      upper = middle;
    } else {
      lower = middle;
      lowerValue = middleValue;
    }
  }
  return lower + (upper - lower) / 2;
}

void appendDistinctOracleRoot(std::vector<Real>& roots, Real root,
                              Real duplicateTolerance = 1e-9) {
  for (const Real recorded : roots) {
    if (std::abs(recorded - root) <= duplicateTolerance) return;
  }
  roots.push_back(root);
}

CubicRootOracle cubicRootOracle(
    const Polynomial<4, Real>& polynomial, Real lower, Real upper,
    const CubicOracleOptions& options = CubicOracleOptions{}) {
  REQUIRE(lower < upper);
  CubicRootOracle result;
  bool zeroPolynomial = true;
  for (int degree = 0; degree < 4; ++degree)
    zeroPolynomial &=
        std::abs(polynomial[degree]) <= options.coefficientTolerance;
  if (zeroPolynomial) {
    result.nonIsolated = true;
    return result;
  }

  std::vector<Real> criticalPoints;
  const Real quadratic = 3 * polynomial[3];
  const Real linear = 2 * polynomial[2];
  const Real constant = polynomial[1];
  if (std::abs(quadratic) > options.coefficientTolerance) {
    const Real discriminant = linear * linear - 4 * quadratic * constant;
    if (discriminant >= 0) {
      const Real squareRoot = std::sqrt(std::max<Real>(0, discriminant));
      criticalPoints.push_back((-linear - squareRoot) / (2 * quadratic));
      criticalPoints.push_back((-linear + squareRoot) / (2 * quadratic));
    }
  } else if (std::abs(linear) > options.coefficientTolerance) {
    criticalPoints.push_back(-constant / linear);
  }
  std::sort(criticalPoints.begin(), criticalPoints.end());

  std::vector<Real> partition{lower};
  for (const Real point : criticalPoints) {
    if (point > lower && point < upper &&
        (partition.empty() || std::abs(point - partition.back()) > 1e-12))
      partition.push_back(point);
  }
  partition.push_back(upper);

  std::vector<Real> roots;
  for (const Real point : partition) {
    if (std::abs(polynomial(point)) <= options.residualTolerance)
      appendDistinctOracleRoot(roots, point, options.duplicateRootTolerance);
  }
  for (std::size_t interval = 0; interval + 1 < partition.size(); ++interval) {
    const Real intervalLower = partition[interval];
    const Real intervalUpper = partition[interval + 1];
    const Real lowerValue = polynomial(intervalLower);
    const Real upperValue = polynomial(intervalUpper);
    if (std::abs(lowerValue) <= options.residualTolerance ||
        std::abs(upperValue) <= options.residualTolerance)
      continue;
    if (std::signbit(lowerValue) != std::signbit(upperValue)) {
      appendDistinctOracleRoot(
          roots, bisectMonotoneRoot(polynomial, intervalLower, intervalUpper),
          options.duplicateRootTolerance);
    }
  }
  std::sort(roots.begin(), roots.end());

  for (const Real root : roots) {
    const Real firstDerivative = polynomial[1] + 2 * polynomial[2] * root +
                                 3 * polynomial[3] * root * root;
    const Real secondDerivative = 2 * polynomial[2] + 6 * polynomial[3] * root;
    const bool evenContact =
        std::abs(firstDerivative) <= 1e-8 && std::abs(secondDerivative) > 1e-8;
    result.roots.push_back(OracleRoot{
        root, evenContact ? CandidateIsolationClass::IsolatedEvenContact
                          : CandidateIsolationClass::IsolatedSignChange});
  }
  return result;
}

struct OracleCheckedEvidenceBatch {
  std::vector<RootCandidateCertificate> certificates;
  std::vector<FunctionValueProposal> ambiguousIntervals;
  std::vector<FunctionValueProposal> emptyIntervals;
  int oracleRootCount = 0;
  int ambiguousProposals = 0;
  int unresolvedRoots = 0;
  int emptyProposals = 0;
  int unmatchedRoots = 0;
  bool nonIsolated = false;

  [[nodiscard]] bool complete() const noexcept {
    return !nonIsolated && ambiguousProposals == 0 && emptyProposals == 0 &&
           unmatchedRoots == 0;
  }
};

OracleCheckedEvidenceBatch oracleCheckedCandidateEvidence(
    const Polynomial<4, Real>& polynomial, int query, Real lower, Real upper,
    int gridCells = 8, int refinementRounds = 4,
    const CubicOracleOptions& oracleOptions = CubicOracleOptions{}) {
  const auto oracle = cubicRootOracle(polynomial, lower, upper, oracleOptions);
  OracleCheckedEvidenceBatch result;
  result.oracleRootCount = static_cast<int>(oracle.roots.size());
  result.nonIsolated = oracle.nonIsolated;
  if (oracle.nonIsolated) return result;

  const auto proposals = adaptiveFunctionValueProposals(
      polynomial, lower, upper, gridCells, refinementRounds);
  std::vector<bool> accounted(oracle.roots.size(), false);
  for (const auto& proposal : proposals) {
    std::vector<std::size_t> containedRoots;
    for (std::size_t index = 0; index < oracle.roots.size(); ++index) {
      if (oracle.roots[index].parameter >= proposal.lower - 1e-10 &&
          oracle.roots[index].parameter <= proposal.upper + 1e-10)
        containedRoots.push_back(index);
    }
    if (proposal.kind == FunctionValueProposalKind::Ambiguous ||
        containedRoots.size() > 1) {
      ++result.ambiguousProposals;
      result.ambiguousIntervals.push_back(proposal);
      result.unresolvedRoots += static_cast<int>(containedRoots.size());
      for (const auto index : containedRoots) accounted[index] = true;
      continue;
    }
    if (containedRoots.empty()) {
      ++result.emptyProposals;
      result.emptyIntervals.push_back(proposal);
      continue;
    }
    const auto rootIndex = containedRoots.front();
    if (accounted[rootIndex]) {
      ++result.ambiguousProposals;
      ++result.unresolvedRoots;
      result.ambiguousIntervals.push_back(proposal);
      continue;
    }
    accounted[rootIndex] = true;
    result.certificates.push_back(RootCandidateCertificate{
        CandidateKey{query, static_cast<int>(result.certificates.size())},
        proposal.lower, proposal.upper, oracle.roots[rootIndex].isolation});
  }
  result.unmatchedRoots =
      static_cast<int>(std::count(accounted.begin(), accounted.end(), false));
  return result;
}

Polynomial<4, Real> cubicWithRoots(Real first, Real second, Real third) {
  return Polynomial<4, Real>{-first * second * third,
                             first * second + first * third + second * third,
                             -(first + second + third), 1};
}

struct KnownRootStressSummary {
  int configurations = 0;
  int oracleRootCountMismatches = 0;
  int oracleNonisolated = 0;
  int certificates = 0;
  int falsePromotions = 0;
  int certifiedRoots = 0;
  int ambiguousRoots = 0;
  int unsafePromotedRoots = 0;
  int missedRoots = 0;
};

template <class Interval>
int countKnownRoots(const std::array<Real, 3>& knownRoots,
                    const Interval& interval) {
  return static_cast<int>(
      std::count_if(knownRoots.begin(), knownRoots.end(), [&](const Real root) {
        return root >= interval.lower && root <= interval.upper;
      }));
}

KnownRootStressSummary runOracleToleranceStress(bool normalizeFunctionScale) {
  constexpr std::array<Real, 6> separations{1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2};
  constexpr std::array<int, 3> refinementRounds{2, 3, 4};
  constexpr std::array<Real, 4> functionScales{1, 1e-4, 1e-8, 1e-12};
  std::mt19937 random(20260811u);
  std::array<std::array<Real, 2>, 12> phases{};
  for (auto& phase : phases) {
    phase[0] = static_cast<Real>(random()) / random.max();
    phase[1] = static_cast<Real>(random()) / random.max();
  }

  KnownRootStressSummary summary;
  int query = 1000;
  for (const auto& phase : phases) {
    for (const Real separation : separations) {
      const Real leftRoot = 0.39 + 0.08 * phase[0];
      const Real rightRoot = leftRoot + separation;
      const Real visibleRoot = 0.80 + 0.10 * phase[1];
      const std::array<Real, 3> knownRoots{leftRoot, rightRoot, visibleRoot};
      const auto unscaledPolynomial =
          cubicWithRoots(leftRoot, rightRoot, visibleRoot);
      for (const int rounds : refinementRounds) {
        for (const Real scale : functionScales) {
          CubicOracleOptions oracleOptions;
          if (normalizeFunctionScale) {
            oracleOptions.coefficientTolerance *= scale;
            oracleOptions.residualTolerance *= scale;
          }
          const auto evidence = oracleCheckedCandidateEvidence(
              unscaledPolynomial * scale, query++, 0, 1, 8, rounds,
              oracleOptions);
          ++summary.configurations;
          summary.oracleRootCountMismatches += evidence.oracleRootCount != 3;
          summary.oracleNonisolated += evidence.nonIsolated;
          summary.certificates +=
              static_cast<int>(evidence.certificates.size());

          // 0: unseen, 1: unresolved, 2: covered by an unsafe promotion,
          // 3: covered by a certificate that contains exactly one known root.
          std::array<int, 3> rootStates{0, 0, 0};
          for (const auto& certificate : evidence.certificates) {
            const int contained = countKnownRoots(knownRoots, certificate);
            if (contained != 1) ++summary.falsePromotions;
            for (std::size_t index = 0; index < knownRoots.size(); ++index) {
              if (knownRoots[index] < certificate.lower ||
                  knownRoots[index] > certificate.upper)
                continue;
              rootStates[index] = contained == 1 ? 3 : 2;
            }
          }
          for (const auto& interval : evidence.ambiguousIntervals) {
            for (std::size_t index = 0; index < knownRoots.size(); ++index) {
              if (rootStates[index] == 0 &&
                  knownRoots[index] >= interval.lower &&
                  knownRoots[index] <= interval.upper)
                rootStates[index] = 1;
            }
          }
          summary.certifiedRoots += static_cast<int>(
              std::count(rootStates.begin(), rootStates.end(), 3));
          summary.ambiguousRoots += static_cast<int>(
              std::count(rootStates.begin(), rootStates.end(), 1));
          summary.unsafePromotedRoots += static_cast<int>(
              std::count(rootStates.begin(), rootStates.end(), 2));
          summary.missedRoots += static_cast<int>(
              std::count(rootStates.begin(), rootStates.end(), 0));
        }
      }
    }
  }
  return summary;
}
}  // namespace

TEST_CASE("Candidate identity rejects residual success at a competing root",
          "[RootFinding][CandidateCertificate][WrongRoot]") {
  const Polynomial<4, Real> equation{-0.09375, 0.6875, -1.5, 1};
  const CandidateKey middleKey{17, 1};
  const RootCandidateCertificate middleCertificate{
      middleKey, 0.35, 0.65, CandidateIsolationClass::IsolatedSignChange};

  ScalarRootOptions fullDomainOptions;
  fullDomainOptions.residualTolerance = 1e-14;
  fullDomainOptions.maxIterations = 200;
  fullDomainOptions.enforceDomain = true;
  fullDomainOptions.lowerBound = 0;
  fullDomainOptions.upperBound = 1;
  const auto wrongRoot =
      secantRootResult(equation, 0.025, 0.075, fullDomainOptions);
  REQUIRE(wrongRoot.converged());
  REQUIRE(std::abs(wrongRoot.fx) <= 1e-14);
  REQUIRE(std::abs(wrongRoot.x - 0.25) <= 1e-12);

  const auto wrongAssessment =
      assessCandidateRoot(wrongRoot, middleCertificate, middleKey, 1e-14,
                          std::abs(equation(wrongRoot.x)), 1e-14);
  REQUIRE(wrongAssessment.status ==
          CandidateAcceptanceStatus::OutsideCandidateInterval);

  const auto localOptions = optionsForCandidate(middleCertificate, 1e-14);
  const auto middleRoot = secantRootResult(equation, 0.45, 0.55, localOptions);
  REQUIRE(middleRoot.converged());
  REQUIRE(std::abs(middleRoot.x - 0.5) <= 1e-12);
  const auto middleAssessment =
      assessCandidateRoot(middleRoot, middleCertificate, middleKey, 1e-14,
                          std::abs(equation(middleRoot.x)), 1e-14);
  REQUIRE(middleAssessment.accepted());

  const CandidateKey staleRequest{16, 1};
  const auto staleAssessment =
      assessCandidateRoot(middleRoot, middleCertificate, staleRequest, 1e-14,
                          std::abs(equation(middleRoot.x)), 1e-14);
  REQUIRE(staleAssessment.status == CandidateAcceptanceStatus::WrongCandidate);
}

TEST_CASE("Candidate classification separates clusters and nonisolated roots",
          "[RootFinding][CandidateCertificate][Degeneracy]") {
  const Polynomial<4, Real> equation{-0.09375, 0.6875, -1.5, 1};
  ScalarRootOptions options;
  options.residualTolerance = 1e-14;
  options.maxIterations = 200;
  const auto scalarRoot = secantRootResult(equation, 0.45, 0.55, options);
  REQUIRE(scalarRoot.converged());

  const CandidateKey clusterKey{23, 0};
  const RootCandidateCertificate unresolvedCluster{
      clusterKey, 0, 1, CandidateIsolationClass::AmbiguousCluster};
  const auto clusterAssessment =
      assessCandidateRoot(scalarRoot, unresolvedCluster, clusterKey, 1e-14,
                          std::abs(equation(scalarRoot.x)), 1e-14);
  REQUIRE(clusterAssessment.status ==
          CandidateAcceptanceStatus::AmbiguousCandidate);

  const Polynomial<4, Real> zeroEquation{0, 0, 0, 0};
  const auto arbitraryZero = secantRootResult(zeroEquation, 0.2, 0.8, options);
  REQUIRE(arbitraryZero.converged());
  REQUIRE(arbitraryZero.iterations == 0);
  const CandidateKey overlapKey{24, 0};
  const RootCandidateCertificate nonIsolated{
      overlapKey, 0.1, 0.9, CandidateIsolationClass::NonIsolatedDegeneracy};
  const auto overlapAssessment = assessCandidateRoot(
      arbitraryZero, nonIsolated, overlapKey, 1e-14, 0, 1e-14);
  REQUIRE(overlapAssessment.status ==
          CandidateAcceptanceStatus::NonIsolatedGeometry);
}

TEST_CASE("Even-contact certificates retain scalar failure boundaries",
          "[RootFinding][CandidateCertificate][EvenContact]") {
  const Polynomial<4, Real> doubleRoot{0.140625, -0.75, 1, 0};
  const CandidateKey contactKey{31, 0};
  const RootCandidateCertificate contactCertificate{
      contactKey, 0.2, 0.5, CandidateIsolationClass::IsolatedEvenContact};
  auto options = optionsForCandidate(contactCertificate, 1e-14, 300);

  const auto contact = secantRootResult(doubleRoot, 0.2, 0.3, options);
  REQUIRE(contact.converged());
  const Real geometricDistance = std::abs(contact.x - 0.375);
  const auto contactAssessment = assessCandidateRoot(
      contact, contactCertificate, contactKey, 1e-14, geometricDistance, 2e-7);
  REQUIRE(contactAssessment.accepted());

  const Polynomial<4, Real> doubleAndSimpleRoot{-0.046875, 0.4375, -1.25, 1};
  const RootCandidateCertificate localDoubleCertificate{
      CandidateKey{32, 0}, 0.05, 0.45,
      CandidateIsolationClass::IsolatedEvenContact};
  options = optionsForCandidate(localDoubleCertificate, 1e-14, 200);
  const auto domainFailure =
      secantRootResult(doubleAndSimpleRoot, 0.06, 0.38, options);
  REQUIRE_FALSE(domainFailure.converged());
  REQUIRE(domainFailure.status == ScalarRootStatus::OutsideDomain);
  const auto failedAssessment = assessCandidateRoot(
      domainFailure, localDoubleCertificate, localDoubleCertificate.key, 1e-14,
      std::numeric_limits<Real>::infinity(), 1e-12);
  REQUIRE(failedAssessment.status == CandidateAcceptanceStatus::ScalarFailure);
}

TEST_CASE("Geometry postconditions reject scale-induced scalar success",
          "[RootFinding][CandidateCertificate][GeometryPostcondition]") {
  const Polynomial<4, Real> geometricGap{-0.375, 1, 0, 0};
  const auto scaledEquation = geometricGap * 1e-14;
  ScalarRootOptions options;
  options.residualTolerance = 1e-12;
  options.maxIterations = 100;
  const auto residualOnly =
      secantRootResult(scaledEquation, 0.35, 0.4, options);
  REQUIRE(residualOnly.converged());
  REQUIRE(residualOnly.iterations == 0);
  REQUIRE(std::abs(residualOnly.fx) <= options.residualTolerance);

  const CandidateKey candidateKey{41, 0};
  const RootCandidateCertificate certificate{
      candidateKey, 0.3, 0.45, CandidateIsolationClass::IsolatedSignChange};
  const Real geometricResidual = std::abs(geometricGap(residualOnly.x));
  REQUIRE(geometricResidual >= 0.02);
  const auto assessment =
      assessCandidateRoot(residualOnly, certificate, candidateKey,
                          options.residualTolerance, geometricResidual, 1e-10);
  REQUIRE(assessment.status ==
          CandidateAcceptanceStatus::GeometryResidualTooLarge);

  const auto stricterScalarAssessment = assessCandidateRoot(
      residualOnly, certificate, candidateKey, 1e-18, geometricResidual, 1);
  REQUIRE(stricterScalarAssessment.status ==
          CandidateAcceptanceStatus::ScalarResidualTooLarge);

  const RootCandidateCertificate invalidCertificate{
      candidateKey, 0.5, 0.5, CandidateIsolationClass::IsolatedSignChange};
  const auto invalidAssessment =
      assessCandidateRoot(residualOnly, invalidCertificate, candidateKey,
                          options.residualTolerance, geometricResidual, 1e-10);
  REQUIRE(invalidAssessment.status ==
          CandidateAcceptanceStatus::InvalidCertificate);
}

TEST_CASE("Oracle-checked proposals isolate separated cubic roots",
          "[RootFinding][CandidateCertificate][EvidenceGeneration]") {
  const std::vector<Real> expectedRoots{0.23, 0.51, 0.77};
  const auto polynomial =
      cubicWithRoots(expectedRoots[0], expectedRoots[1], expectedRoots[2]);
  const auto evidence =
      oracleCheckedCandidateEvidence(polynomial, 51, 0, 1, 8, 4);
  INFO("certificates=" << evidence.certificates.size()
                       << ", ambiguous=" << evidence.ambiguousProposals
                       << ", empty=" << evidence.emptyProposals
                       << ", unmatched=" << evidence.unmatchedRoots);
  REQUIRE(evidence.oracleRootCount == 3);
  REQUIRE(evidence.certificates.size() == 3);
  REQUIRE(evidence.ambiguousProposals == 0);
  REQUIRE(evidence.emptyProposals == 0);
  REQUIRE(evidence.unmatchedRoots == 0);
  REQUIRE(evidence.complete());

  for (std::size_t index = 0; index < evidence.certificates.size(); ++index) {
    const auto& certificate = evidence.certificates[index];
    REQUIRE(certificate.key.query == 51);
    REQUIRE(certificate.key.candidate == static_cast<int>(index));
    REQUIRE(certificate.isolation ==
            CandidateIsolationClass::IsolatedSignChange);
    int containedRoots = 0;
    for (const Real root : expectedRoots) {
      containedRoots += root >= certificate.lower && root <= certificate.upper;
    }
    REQUIRE(containedRoots == 1);

    const auto options = optionsForCandidate(certificate, 1e-12, 100);
    const auto scalarResult = secantRootResult(polynomial, certificate.lower,
                                               certificate.upper, options);
    REQUIRE(scalarResult.converged());
    const auto assessment =
        assessCandidateRoot(scalarResult, certificate, certificate.key, 1e-12,
                            std::abs(polynomial(scalarResult.x)), 1e-12);
    REQUIRE(assessment.accepted());
  }
}

TEST_CASE("Oracle-checked evidence distinguishes even contacts",
          "[RootFinding][CandidateCertificate][EvidenceGeneration]"
          "[EvenContact]") {
  constexpr Real doubleRoot = 0.373;
  constexpr Real simpleRoot = 0.77;
  const auto polynomial = cubicWithRoots(doubleRoot, doubleRoot, simpleRoot);
  const auto evidence =
      oracleCheckedCandidateEvidence(polynomial, 52, 0, 1, 8, 4);
  INFO("certificates=" << evidence.certificates.size()
                       << ", ambiguous=" << evidence.ambiguousProposals
                       << ", empty=" << evidence.emptyProposals
                       << ", unmatched=" << evidence.unmatchedRoots);
  REQUIRE(evidence.oracleRootCount == 2);
  REQUIRE(evidence.certificates.size() == 2);
  REQUIRE(evidence.complete());

  int evenContacts = 0;
  int signChanges = 0;
  for (const auto& certificate : evidence.certificates) {
    if (certificate.isolation == CandidateIsolationClass::IsolatedEvenContact) {
      ++evenContacts;
      REQUIRE(doubleRoot >= certificate.lower);
      REQUIRE(doubleRoot <= certificate.upper);
    } else {
      ++signChanges;
      REQUIRE(simpleRoot >= certificate.lower);
      REQUIRE(simpleRoot <= certificate.upper);
    }
  }
  REQUIRE(evenContacts == 1);
  REQUIRE(signChanges == 1);
}

TEST_CASE("Oracle checks refuse close clusters false valleys and coincidence",
          "[RootFinding][CandidateCertificate][EvidenceGeneration]"
          "[Degeneracy]") {
  constexpr Real closeRoot0 = 0.5001;
  constexpr Real closeRoot1 = 0.5002;
  constexpr Real visibleRoot = 0.9137;
  const auto closePair = cubicWithRoots(closeRoot0, closeRoot1, visibleRoot);
  const auto closeEvidence =
      oracleCheckedCandidateEvidence(closePair, 53, 0, 1, 8, 3);
  INFO("close certificates=" << closeEvidence.certificates.size()
                             << ", ambiguous="
                             << closeEvidence.ambiguousProposals
                             << ", unresolved=" << closeEvidence.unresolvedRoots
                             << ", unmatched=" << closeEvidence.unmatchedRoots);
  REQUIRE(closeEvidence.oracleRootCount == 3);
  REQUIRE(closeEvidence.certificates.size() == 1);
  REQUIRE(closeEvidence.ambiguousProposals == 1);
  REQUIRE(closeEvidence.unresolvedRoots == 2);
  REQUIRE(closeEvidence.unmatchedRoots == 0);
  REQUIRE_FALSE(closeEvidence.complete());
  REQUIRE(visibleRoot >= closeEvidence.certificates.front().lower);
  REQUIRE(visibleRoot <= closeEvidence.certificates.front().upper);
  REQUIRE_FALSE((closeRoot0 >= closeEvidence.certificates.front().lower &&
                 closeRoot0 <= closeEvidence.certificates.front().upper));
  REQUIRE_FALSE((closeRoot1 >= closeEvidence.certificates.front().lower &&
                 closeRoot1 <= closeEvidence.certificates.front().upper));

  constexpr Real valleyCenter = 0.373;
  constexpr Real positiveMinimum = 1e-6;
  const Polynomial<4, Real> positiveValley{
      valleyCenter * valleyCenter + positiveMinimum, -2 * valleyCenter, 1, 0};
  const auto valleyEvidence =
      oracleCheckedCandidateEvidence(positiveValley, 54, 0, 1, 8, 4);
  REQUIRE(valleyEvidence.oracleRootCount == 0);
  REQUIRE(valleyEvidence.certificates.empty());
  REQUIRE(valleyEvidence.emptyProposals == 1);
  REQUIRE_FALSE(valleyEvidence.complete());

  const Polynomial<4, Real> zeroPolynomial{0, 0, 0, 0};
  const auto coincidentEvidence =
      oracleCheckedCandidateEvidence(zeroPolynomial, 55, 0, 1, 8, 4);
  REQUIRE(coincidentEvidence.nonIsolated);
  REQUIRE(coincidentEvidence.certificates.empty());
  REQUIRE_FALSE(coincidentEvidence.complete());
}

TEST_CASE("Known roots expose absolute oracle tolerance scale failures",
          "[RootFinding][CandidateCertificate][TolerancePressure]") {
  const auto absolute = runOracleToleranceStress(false);
  const auto normalized = runOracleToleranceStress(true);
  INFO("absolute: configurations="
       << absolute.configurations
       << ", oracle-count-mismatches=" << absolute.oracleRootCountMismatches
       << ", nonisolated=" << absolute.oracleNonisolated
       << ", certificates=" << absolute.certificates
       << ", false-promotions=" << absolute.falsePromotions
       << ", certified-roots=" << absolute.certifiedRoots
       << ", ambiguous-roots=" << absolute.ambiguousRoots
       << ", unsafe-promoted-roots=" << absolute.unsafePromotedRoots
       << ", missed-roots=" << absolute.missedRoots);
  INFO("normalized: configurations="
       << normalized.configurations
       << ", oracle-count-mismatches=" << normalized.oracleRootCountMismatches
       << ", nonisolated=" << normalized.oracleNonisolated
       << ", certificates=" << normalized.certificates
       << ", false-promotions=" << normalized.falsePromotions
       << ", certified-roots=" << normalized.certifiedRoots
       << ", ambiguous-roots=" << normalized.ambiguousRoots
       << ", unsafe-promoted-roots=" << normalized.unsafePromotedRoots
       << ", missed-roots=" << normalized.missedRoots);

  constexpr int configurationsPerStrategy = 12 * 6 * 3 * 4;
  constexpr int knownRootsPerConfiguration = 3;
  REQUIRE(absolute.configurations == configurationsPerStrategy);
  REQUIRE(normalized.configurations == configurationsPerStrategy);
  REQUIRE(absolute.oracleRootCountMismatches == 453);
  REQUIRE(absolute.oracleNonisolated == 0);
  REQUIRE(absolute.certificates == 1153);
  REQUIRE(absolute.falsePromotions == 343);
  REQUIRE(absolute.certifiedRoots == 810);
  REQUIRE(absolute.ambiguousRoots == 1042);
  REQUIRE(absolute.unsafePromotedRoots == 686);
  REQUIRE(absolute.missedRoots == 54);
  REQUIRE(normalized.oracleRootCountMismatches == 0);
  REQUIRE(normalized.oracleNonisolated == 0);
  REQUIRE(normalized.certificates == 864);
  REQUIRE(normalized.falsePromotions == 0);
  REQUIRE(normalized.certifiedRoots == 864);
  REQUIRE(normalized.ambiguousRoots == 1728);
  REQUIRE(normalized.unsafePromotedRoots == 0);
  REQUIRE(normalized.missedRoots == 0);
  REQUIRE(absolute.certifiedRoots + absolute.ambiguousRoots +
              absolute.unsafePromotedRoots + absolute.missedRoots ==
          configurationsPerStrategy * knownRootsPerConfiguration);
  REQUIRE(normalized.certifiedRoots + normalized.ambiguousRoots +
              normalized.unsafePromotedRoots + normalized.missedRoots ==
          configurationsPerStrategy * knownRootsPerConfiguration);
}
