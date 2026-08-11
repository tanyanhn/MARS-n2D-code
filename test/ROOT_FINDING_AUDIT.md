# Root-finding audit workflow

The default production strategy remains the existing `root/fzero`
implementation. Setting `MARS_ROOT_STRATEGY=hybrid` enables endpoint secant
with a legacy-style Newton fallback at two approved call sites only:

- grid-line/spline intersection in CutCell;
- point location.

Curve comparison and all xor-area branches continue to use legacy Newton. The
hybrid implementation constructs the derivative polynomial lazily, only after
secant fails. Any unknown or unset strategy value selects legacy Newton.

The audit wrapper is inactive unless `MARS_ROOT_AUDIT_CSV` names an output
file. Audit mode intentionally returns the unchanged legacy result even if the
hybrid runtime strategy was requested. The test-side observer evaluates four
shadow candidates on the same polynomial:

1. domain-constrained backtracking Newton from the production initial value;
2. domain-constrained secant from the local interval endpoints;
3. domain-constrained secant from a quarter-interval neighborhood of the
   production initial value;
4. endpoint secant followed by unconstrained backtracking Newton from the
   production initial value if the secant phase does not converge.

The fourth policy preserves both phase results and accumulates their function,
derivative, iteration, and backtracking counts. Its audit result is never
returned to geometry code.

## Build and short regression

```sh
cmake --build build --parallel
ctest --test-dir build --output-on-failure \
  -R '^(testPolynomial|TestCutCell|TestInterfaceGraph|RootFindingAuditCorpus|RootMultiplicityGeometry|RootSeedLocalization|RootCandidateCertificate|RootStoppingAuditAnalysis|RootGeometryAuditAnalysis)$'
```

`testPolynomial` includes synthetic success/failure cases and a polynomial
captured from a real grid-line call where endpoint secant leaves the local
parameter interval. It also verifies call-site gating, fallback, and the
audit-always-legacy rule. Explicit degeneracy cases cover double and triple
roots, an endpoint root, a zero polynomial, a nonzero constant, and a multiple
root that exhausts a deliberately small iteration budget. The zero-polynomial
case documents residual semantics only: returning a zero-residual parameter
does not certify an isolated geometric intersection.

`RootFindingAuditCorpus` exercises vertical, horizontal, and general-line
branches in `xorArea`, then directly compares legacy and hybrid CutCell topology
and coefficients. Its geometry cases distinguish grid-aligned extrema, which
`makeMonotonic` and the caller handle as segment endpoints, from extrema lying
`4e-12` to either side of a grid line, which exercise near-tangent crossing and
non-crossing decisions.

`RootMultiplicityGeometry` maps same-side and exceptional initial-error ratios
for isolated multiple roots. `RootSeedLocalization` is a test-only,
function-value-only prototype: it refines a unique sign-change cell for a
simple-root candidate, or locates a unique local valley of `|f|` and chooses an
outer-to-inner same-side pair for an even-root candidate. A sampled valley is
not a root certificate; the tests therefore include a positive local minimum
that must fail the residual postcondition. Multiple candidates are reported as
ambiguous. The fixed sampling grid is not a certified-complete intersection
detector and is not used by production geometry code.

Additional boundary tests place two simple roots inside one unsampled cell.
The fixed grid reports one same-side valley candidate rather than two roots;
with a third visible root, it localizes the visible sign change while the close
pair remains hidden. A positive flat-bottom valley returns no candidate, and
nearly equal nonconstant values exercise the explicit secant-denominator
failure. These are counterexamples to sampling completeness, not production
defects.

The same test target contains a function-value-only safeguarded prototype for
an already isolated sign-changing bracket. It accepts a secant candidate only
when the point is safely inside the bracket and otherwise bisects. This keeps
every evaluated parameter in the bracket for the recorded overshoot polynomial
and an odd multiple root. It rejects an even-root interval with equal endpoint
signs, so the prototype does not replace same-side multiple-root analysis or
candidate geometry. It is a test scaffold rather than Brent's method and is not
called by production code.

`RootCandidateCertificate` is a separate test-only contract between candidate
geometry and local scalar refinement. A query/candidate key carries root
identity across the call, while an interval and isolation class distinguish an
isolated sign change, an isolated even contact, an unresolved cluster, and a
nonisolated degeneracy. The acceptance prototype separately reports stale or
wrong identity, interval escape, scalar failure, residual mismatch, and
geometry-postcondition failure. It accepts neither a competing zero with a
small residual nor an arbitrary zero of a coincident function. A controlled
even-contact result is accepted, while another same-sign candidate retains its
structured secant domain failure. The acceptance contract itself consumes
upstream isolation evidence rather than generating it.

The same target now includes a separate evidence-generation scaffold. It first
enumerates sign-change cells and same-sign `|f|` valleys from function values,
then refines only those local proposals. A cubic-polynomial test oracle uses
coefficient derivatives, critical points, and monotone subintervals to count
the roots in each proposal. Only a proposal containing exactly one oracle root
is promoted to the identity/interval contract. Three separated simple roots
produce three contracts; a double contact plus a simple root produces one
even-contact and one sign-change contract. The pair `0.5001,0.5002` remains one
unresolved cluster at the chosen refinement budget while the separated root
`0.9137` is retained. A positive valley is rejected as empty, and the zero
polynomial is classified as nonisolated. The coefficient oracle is test-only;
it neither supplies a production function-value certificate nor proves the
proposal sampler complete. Its floating coefficient, residual, and duplicate-
root tolerances are controlled test settings rather than exact algebraic
certification thresholds.

A scale-pressure regression now checks that qualification rather than assuming
it. It uses seed `20260811` to generate 12 reproducible within-cell phases, then
crosses six close-pair separations (`1e-5` through `1e-2`), refinement rounds
`2, 3, 4`, and function scales `1, 1e-4, 1e-8, 1e-12`: 864 constructed
three-root cubics per tolerance policy. The three construction roots provide an
independent posterior check on every promoted and ambiguous interval. With the
old fixed absolute coefficient/residual tolerances, 453 oracle root counts were
wrong and 343 intervals containing two construction roots were falsely promoted
as single-root certificates; those unsafe promotions covered 686 roots. Scaling
the coefficient and residual tolerances with the polynomial scale produced zero
oracle-count mismatches and zero false promotions in this matrix. It certified
the separated visible root in all 864 configurations and conservatively retained
all 1,728 close-pair roots as ambiguous.

This result diagnoses the controlled test oracle, not the production MARS
solver. Scale normalization is necessary for this matrix but is not a general
floating-point root certificate: the parameter-space duplicate threshold remains
separate, the close pairs remain unresolved, and the finite sampler still has no
completeness guarantee. The fixed absolute run is retained as a negative control
so that a scale-induced false certificate cannot silently return.

`RootMultiplicityGeometry` now adds a separate stopping-pressure matrix for the
factorized functions `s(x-0.373)^m`, with multiplicities `1--6` and scales `1`,
`1e-4`, `1e-8`, `1e-12`, `1e-16`. All 30 cases meet either tested residual policy. A
fixed absolute `1e-12` tolerance stops at the initial point in 15 cases, and only
3 returned parameters meet the test's independent `1e-8` error threshold. Scaling
the residual tolerance with `s` removes all initial-point stops and preserves the
status, iteration count, and parameter-acceptance class across scales, although
one returned parameter is not bitwise identical. Only 5 of its 30 results meet
the independent parameter threshold; the other 25 are residual-only successes,
all at multiplicity greater than one. Scale normalization therefore repairs one
failure mode but does not convert a multiple-root residual into a parameter or
geometry certificate. The `1e-8` threshold is a controlled reporting value, not
a proposed production tolerance.

A second matrix uses the same root, multiplicities `2--6`, four scales, and a
scale-normalized `1e-30` residual request. Secant on the factorized expression
converges in all 20 cases. With the mathematically equivalent expanded
coefficient/Horner expression, secant converges in 11 and reports nine denominator
failures; every failure has equal floating function values at two distinct
parameters. Backtracking Newton converges in 16 expanded cases and reports four
`max_backtracks` failures because no trial gives a strict residual decrease. In
12 cases, evaluating the expanded expression at the stored construction root is
already above the requested tolerance. These controlled counts expose an
evaluation floor and representation dependence, not a general secant/Newton
ranking. An additional ULP-scale case places the mathematical zero between
adjacent representable parameters: secant repeats the current floating parameter
then reports a zero denominator, while Newton cannot accept any decreasing trial.
Neither structured failure is promoted to convergence.

A deterministic resolution sweep holds the left root at `0.5001`, varies nine
root separations from `1e-5` through `1e-1`, and varies zero through six
refinement rounds. The numbers of pairs classified as ambiguous rather than as
one descent candidate are `0, 1, 3, 4, 5, 8, 8`; the `1e-5` pair remains hidden
at round six. This table characterizes one alignment of roots and samples, not
a universal separation threshold.

A second deterministic stress scan varies five within-cell phases, eight
off-grid separations, grid counts `4, 8, 16`, and zero through five refinement
rounds. Among the 40 phase/separation pairs for each grid count, the ambiguous
counts by refinement round are respectively `1, 3, 4, 5, 11, 13`, `1, 7, 14,
20, 22, 29`, and `3, 11, 23, 29, 39, 40`. Greater sampling depth exposes more
close pairs in this scan, but finite sampling still supplies neither a universal
separation threshold nor a completeness proof.

`RootMultiplicityGeometry` also scans secant attraction basins for controlled
cubic coordinate equations. Twenty interior sample parameters produce 380
ordered, unequal initial pairs. For roots `0.25, 0.5, 0.75`, treating `0.5` as
the target gives 134 target-root successes, 96 residual successes at each
competing root, and 54 domain failures. For a double target at `0.25` plus a
simple competitor at `0.75`, the counts are 194 target successes, 94 competing-
root successes, and 92 domain failures. Thus scalar residual success does not
identify the intended geometric root when the candidate interval contains
several roots.

Repeating the scans with domains that contain only the intended root removes
all competing-root successes. The three-simple-root case then has 364 target
successes and 16 explicit domain failures; the double/simple case has 279
target successes and 101 domain failures. Domain localization converts the
tested silent wrong-root outcomes into either target convergence or a
structured failure, but it does not itself guarantee secant convergence. These
are deterministic control polynomials, not recorded production calls; the
`1e-6` root-assignment radius is only a test reporting tolerance.

`RootSeedLocalization` also links the existing GSL dependency and calls its
`brent` bracket solver as an external baseline. On the localized recorded
simple root, raw secant and GSL each use four solver function evaluations, the
guarded prototype uses sixteen, and Newton uses three function plus two
derivative evaluations. On one triple-root bracket, raw secant uses 46 function
evaluations, the guarded prototype 22, GSL 56 solver callback evaluations, and
Newton 29 function plus 28 derivative evaluations. The GSL test wrapper makes
one additional residual evaluation per iteration; those checks are recorded
separately. These two controlled cases are not a timing benchmark or a general
method ranking. GSL Brent, like any sign-change bracket solver, does not cover
the tested even root with same-sign endpoints.

The recorded overshoot polynomial already has opposite signs at the full
expected-domain endpoints. Starting directly from that full interval therefore
removes the 36-evaluation fixed-grid localization overhead: the guarded
prototype converges with 20 function evaluations, while GSL uses eight solver
callbacks plus six wrapper residual checks. Both stay inside the expected
domain. The guarded prototype meets the `2e-16` residual tolerance with a
`1.19e-14` parameter difference from the stored reference, which is why the
test checks residual and parameter agreement separately.

Run the short geometry tests in both production modes with CSV auditing off:

```sh
ctest --test-dir build --output-on-failure \
  -R '^(testPolynomial|TestCutCell|TestInterfaceGraph|RootFindingAuditCorpus|RootMultiplicityGeometry|RootSeedLocalization|RootCandidateCertificate|RootStoppingAuditAnalysis|RootGeometryAuditAnalysis)$'
MARS_ROOT_STRATEGY=hybrid \
  ctest --test-dir build --output-on-failure \
    -R '^(testPolynomial|TestCutCell|TestInterfaceGraph|RootFindingAuditCorpus|RootMultiplicityGeometry|RootSeedLocalization|RootCandidateCertificate|RootStoppingAuditAnalysis|RootGeometryAuditAnalysis)$'
```

## Collect audit CSV files

Choose a new output directory and set a row limit appropriate for the test:

```sh
audit_dir=$(mktemp -d /tmp/mars-root-audit.XXXXXX)
MARS_ROOT_AUDIT_CSV="$audit_dir/cutcell.csv" \
MARS_ROOT_AUDIT_MAX_RECORDS=200000 \
  ./build/test/TestCutCell
MARS_ROOT_AUDIT_CSV="$audit_dir/interface-graph.csv" \
MARS_ROOT_AUDIT_MAX_RECORDS=200000 \
  ./build/test/TestInterfaceGraph
MARS_ROOT_AUDIT_CSV="$audit_dir/xor-area.csv" \
MARS_ROOT_AUDIT_MAX_RECORDS=200000 \
  ./build/test/RootFindingAuditCorpus '[RootFindingAudit][XorArea]'
MARS_ROOT_AUDIT_CSV="$audit_dir/mars-selected-hybrid.csv" \
MARS_ROOT_AUDIT_MAX_RECORDS=200000 \
  ./build/test/TestMARSn2D '[Dynamic][Pig][T4][Vortex][Order4]'
```

Do not reuse a valuable file path: the recorder opens the requested CSV with
truncation. CSV collection adds multiple shadow solves and file I/O, so its wall
time is not a production performance measurement.

## Summarize

```sh
python3 test/analyze_root_audit.py \
  --derivative-cost-ratio 0.807 "$audit_dir"/*.csv
```

The default ratio is the local synthetic Horner microbenchmark result, not a
portable constant. The analyzer reports evaluation-count estimates and root
differences; these do not replace geometry-level equivalence checks or repeated
end-to-end timing with auditing disabled. It also reports two screening
diagnostics:

- derivative cancellation ratio
  `|f'(x)| / sum_i |i a_i x^(i-1)|`;
- returned-root distance to the nearest expected-domain endpoint, normalized by
  domain width.

These are candidate filters, not proofs of multiplicity or geometric
degeneracy. Exact follow-up requires derivative-order checks and the original
geometry.

## Audit finite-precision stopping against the recorded corpus

`analyze_root_stopping.py` preserves each saved long-double coefficient text
as a decimal value and reconstructs each returned binary64 parameter, then
refines the root locally from the legacy return with 80-digit decimal
arithmetic. The command used for the complete four-file corpus asserts both the
expected row count and complete local refinement:

```sh
python3 test/analyze_root_stopping.py \
  --expect-rows 120192 --require-complete-reference \
  "$audit_dir/cutcell.csv" \
  "$audit_dir/interface-graph.csv" \
  "$audit_dir/mars-selected-hybrid.csv" \
  "$audit_dir/xor-area.csv"
```

This is a local scalar audit, not a global root-isolation proof. Starting from
the legacy return deliberately asks how each recorded successful return relates
to that local polynomial root; it cannot establish that the caller selected the
intended geometric candidate. “Exact residual” in the report means decimal
evaluation of the saved long-double coefficient text, not exact source
geometry. The 64-significand-bit Horner floor is a standard roundoff model, not
a claim that every solver path used precisely that evaluation path. The
normalized `1e-8`
parameter threshold is a reporting value rather than a production geometry
tolerance, and ULP counts near a zero return can be enormous without implying a
large absolute error.

An earlier analyzer version incorrectly rounded coefficients through binary64.
Of 478,580 saved coefficient values, 474,872 do not survive that conversion
unchanged; the largest absolute text-to-binary64 difference is about
`4.94e-14`. The parameter statistics below were unchanged after correcting the
parser, but the evaluation-floor and boundary counts were not. This correction
is why the coefficient and returned-parameter representations are now stated
separately.

On the saved 120,192-row corpus, all local references refined successfully.
Every reported successful result met the requested residual when the recorded
long-double coefficient text was reevaluated in decimal arithmetic: 120,192 legacy,
120,184 shadow Newton, 120,191 endpoint secant, 120,126 local secant, and
120,192 hybrid returns. The local reference lay just outside the recorded
expected domain in 27 cases: 18 curve-comparison calls, eight point-location
calls, and one horizontal xor-area call. The maximum excess was `1.69637e-8`
of the domain width; these
are boundary-resolution observations, not evidence that a general domain
guarantee has been proved.

Relative to the local reference, the legacy and hybrid returns exceeded the
report-only `1e-8` normalized parameter threshold in 1,446 and 9,837 cases,
respectively. Almost all came from point location (1,443 legacy and 9,834
hybrid); no grid-line/spline return exceeded it. The overall normalized
parameter p99/max were `2.13053e-8`/`2.92354e-5` for legacy and
`2.8314e-7`/`2.51459e-5` for hybrid. This separation between residual success
and parameter agreement is consistent with the controlled stopping-pressure
tests. The enriched corpus described below now contains local candidate and
two-coordinate evidence for the two supported call sites, but still does not
contain a global CutCell or topology certificate.

For 2,141 legacy and 1,948 hybrid returns, the decimal reconstructed residual
was already at or below the standard 64-significand-bit Horner roundoff model;
the same
counts fell within the corresponding first-order parameter-floor model. These
counts describe a modelled finite-precision floor. They do not rank algorithms
and do not supersede the existing geometry regression or end-to-end timing.

## Map local root returns to two-coordinate geometry evidence

When CSV auditing is enabled, grid-line/spline and point-location calls now
attach a process-local candidate id, curve and monotone-piece indices,
coordinate/query/grid-line indices, expected-domain provenance, initial-value
source, the unsolved coordinate polynomial, and the relevant target
coordinate. Candidate ids are scoped to one CSV because each test executable
is a separate process. This metadata is not constructed when the observer is
off, and it does not alter the returned legacy result or the default strategy.

`analyze_root_geometry.py` uses the enriched fields to reconstruct the local
curve point at each successful scalar return and at the decimal local
reference:

```sh
python3 test/analyze_root_geometry.py \
  --expect-rows 120192 \
  --require-complete-reference --require-complete-metadata \
  "$audit_dir/cutcell.csv" \
  "$audit_dir/interface-graph.csv" \
  "$audit_dir/mars-selected-hybrid.csv" \
  "$audit_dir/xor-area.csv"
```

All 94,468 grid-line and 25,656 point-location rows had complete metadata and
distinct per-file candidate ids; all local references refined. Grid-line
insertion/rejection agreed with the local reference for every successful
legacy, Newton, endpoint-secant, local-secant, and hybrid result. Point-location
parameter handling likewise had zero action mismatches: the reference actions
were 25,639 interior, eight lower clamps, and nine upper clamps. No actual
second-attempt root call occurred in this corpus.

The point-location local normal-sign/ON relation had zero mismatches for every
successful result: 25,656 legacy, Newton, endpoint-secant, and hybrid returns,
and 25,644 local-secant returns. This reproduces one candidate's local
tolerance and normal rule, including the production candidate convention
`aim={query_x, curve_y(parameter)}`; it does not replay global closest-candidate
selection or prove the final point-location result.

Using the recorded scalar residual tolerance only as a diagnostic denominator,
the two-coordinate curve-point drift exceeded that value in 1,224 legacy and
2,478 hybrid grid-line calls, and in 190 legacy and 1,125 hybrid point-location
calls. The corresponding maximum absolute drifts were `5.09423e-15`,
`1.70642e-14`, `1.57775e-9`, and `1.83508e-9`. These counts are not geometry
failures because no production geometry tolerance has been defined by this
comparison. They show why scalar residual tolerance, parameter error, local
curve-point drift, candidate selection, and final caller classification must
remain separate evidence layers.

## Replay the real root workload

`RootFindingReplayBenchmark` removes geometry and CSV parsing from the timed
region, then alternates legacy and hybrid passes over the recorded polynomial,
initial value, tolerance, domain, and call-site data:

```sh
cmake --build build --target RootFindingReplayBenchmark
./build/test/RootFindingReplayBenchmark \
  "$audit_dir/mars-selected.csv" 9 5000000
```

The last argument is the approximate number of root calls in each timed pass.
This benchmark measures the root kernel. It must not be reported as end-to-end
MARS acceleration.

`RootProtectionReplayBenchmark` is a separate, test-only replay for endpoint
secant, the conservative bracket-preserving secant/bisection prototype, and
GSL Brent. It reads the CSV without modifying it and allocates one GSL solver
per timed pass, outside the timed region:

```sh
cmake --build build --target RootProtectionReplayBenchmark
taskset -c 3 ./build/test/RootProtectionReplayBenchmark \
  "$audit_dir/mars-selected-hybrid.csv" 9 5000000
```

The GSL report separates solver callbacks from the wrapper's explicit residual
checks. The custom protected method uses a fixed 10% endpoint guard and is a
reliability scaffold, not an optimized production implementation.

## Local validation result (2026-08-11)

These measurements describe one release build and are evidence for experiment
planning, not portable performance claims:

- two independent replays of 115,877 supported calls from the dynamic Pig15
  MARS audit: legacy `70.23--72.19 ns/call`, hybrid
  `39.42--40.27 ns/call` (43.9--44.2% lower kernel time);
- maximum legacy/hybrid parameter difference in that replay:
  `1.835e-9`; both returned roots met their requested residual criterion;
- all 115,877 supported calls in the persisted dynamic Pig15 corpus have
  opposite signs at the recorded expected-domain endpoints. Full-interval raw
  secant converged in 115,876 cases and reported one `outside_domain` failure;
  the protected prototype and GSL Brent each converged in all 115,877 cases,
  stayed in the interval under the recorded checks, and met the requested
  residual criterion;
- raw secant, the protected prototype, and GSL used means of `5.007`, `26.304`,
  and `4.815` solver function evaluations per call, respectively. The GSL
  wrapper also performed `2.815` residual checks per call, for `7.630` total
  polynomial evaluations. Maximum parameter differences from the legacy
  returned value were `1.835e-9`, `1.582e-9`, and `1.626e-9`;
- in two CPU-3-pinned, nine-repeat replays of about five million calls per timed
  pass, raw secant measured `46.33--47.12 ns/call`, the conservative protected
  prototype `197.84--198.29 ns/call`, and GSL Brent `98.90--99.40 ns/call`.
  Thus the tested protections repair the one observed failure but cost more on
  this endpoint-sign-changing corpus, which has no screened multiple-root
  candidates; these kernel timings do not rank all algorithms or imply
  end-to-end MARS performance;
- two 380-pair controlled attraction-basin scans show 192/380 and 94/380
  residual successes at competing roots when the full domain contains several
  roots. Restricting the expected domain to a single candidate root removes
  those wrong-root successes but leaves 16/380 and 101/380 structured domain
  failures; candidate isolation and local convergence remain separate duties;
- the candidate-evidence target retains the four contract checks and the three
  oracle-checked proposal cases, then adds the 864-configuration-per-policy
  scale-pressure regression. It promotes separated simple/even roots, keeps
  close pairs unresolved when the oracle tolerance is scale-normalized, rejects
  a positive valley, and classifies coincidence as nonisolated. Its fixed
  absolute negative control records 453 wrong oracle root counts and 343 false
  single-root promotions, whereas the scale-normalized control records zero of
  each. The oracle remains a controlled cubic test reference, not a production
  isolator or a completeness certificate;
- the 19-case, 819-assertion multiplicity/geometry target adds the two stopping-
  pressure matrices and the ULP-scale unrepresentable-root case. It separates
  scale-normalized residual consistency from parameter accuracy, and separates
  algebraic convergence from floating evaluation floors. These are constructed
  functions rather than recorded production root calls;
- corrected long-double-text stopping analysis retains zero requested-residual
  violations but records 27 local references just outside their strict domain
  and only 2,141/1,948 legacy/hybrid returns below the 64-bit Horner model. The
  enriched 120,192-row corpus has complete local geometry metadata for all
  94,468 grid-line and 25,656 point-location rows. All successful methods have
  zero local caller-action changes, and point-location has zero local
  normal-relation changes; curve-point drift counts remain diagnostic rather
  than production geometry failures or a global closest-candidate proof;
- 12 alternating pairs: `TestCutCell` hybrid median was 2.39% slower and
  `TestInterfaceGraph` differed by 0.07%, so neither short test demonstrated an
  end-to-end speedup;
- two post-warm-up alternating dynamic Pig15 pairs differed by -0.06% and
  +0.59%; a fixed-seed pair was 64.30 s legacy and 65.34 s hybrid. These values
  are within run-to-run/system variation and do not demonstrate end-to-end
  acceleration;
- the fixed-seed Pig15 summary file was byte-identical. Initial and final
  CutCell dumps had identical topology and value counts. Their maximum absolute
  numeric differences were `1.342e-10` and `7.716e-11`, with RMS differences
  `1.709e-13` and `1.548e-13`, respectively.
- in the 115,877-call dynamic Pig15 corpus, the minimum derivative cancellation
  ratio was `0.412` overall (`0.756` for point location); no call was at or below
  `1e-6`, and no returned root was within `1e-8` normalized distance of an
  expected-domain endpoint. Thus this performance corpus contains no numerical
  evidence of a multiple-root call and cannot validate the dissertation's
  multiple-root theory by itself.
- across all 120,192 recorded calls, no derivative ratio was at or below
  `1e-6`; 60 returned roots were within `1e-8` normalized endpoint distance,
  including all 36 curve-comparison calls, 17 point-location calls, six
  grid-line calls, and one horizontal xor-area call. These are endpoint/caller
  candidates, not evidence of multiple roots.

The apparent conflict is an Amdahl-law result: although the isolated root
kernel is materially faster, saving roughly 32 ns on about 116 thousand calls
is only a few milliseconds in a roughly 65-second interface-tracking run. A
larger end-to-end gain requires either many more root calls, a more expensive
derivative/function model, or optimization of a higher-cost MARS stage.
