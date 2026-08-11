#include <cmath>
#include <limits>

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
