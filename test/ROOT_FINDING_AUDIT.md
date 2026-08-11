# Root-finding audit workflow

This branch keeps the existing `root/fzero` implementation as the production
result. The audit wrapper is inactive unless `MARS_ROOT_AUDIT_CSV` names an
output file. When enabled, the test-side observer records the unchanged legacy
result and evaluates four shadow candidates on the same polynomial:

1. domain-constrained backtracking Newton from the production initial value;
2. domain-constrained secant from the local interval endpoints;
3. domain-constrained secant from a quarter-interval neighborhood of the
   production initial value;
4. endpoint secant followed by unconstrained backtracking Newton from the
   production initial value if the secant phase does not converge.

The fourth policy preserves both phase results and accumulates their function,
derivative, iteration, and backtracking counts. It is still a shadow policy: its
root is not returned to CutCell, point location, curve comparison, or xor-area
code.

## Build and short regression

```sh
cmake --build build --parallel
ctest --test-dir build --output-on-failure \
  -R '^(testPolynomial|TestCutCell|TestInterfaceGraph|RootFindingAuditCorpus)$'
```

`testPolynomial` includes synthetic success/failure cases and a polynomial
captured from a real grid-line call where endpoint secant leaves the local
parameter interval. `RootFindingAuditCorpus` exercises vertical, horizontal,
and general-line branches in `xorArea`.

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
  ./build/test/RootFindingAuditCorpus
MARS_ROOT_AUDIT_CSV="$audit_dir/mars-selected.csv" \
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
end-to-end timing with auditing disabled.
