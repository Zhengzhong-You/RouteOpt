# RouteOpt solver interface

[Choose a solver and download its SDK](../../../README.md#choose-an-lp-and-mip-solver). Use one solver per build. The public entry point is [RouteOpt::Solver](include/solver.hpp).

## Setup

Install only the SDK for the selected solver. On macOS, use `brew install highs` for HiGHS or `brew install scip` for SCIP. HiGHS needs a standard 32-bit index build with C++ headers. For either open-source library, point `CMAKE_PREFIX_PATH` at its prefix if CMake cannot locate it. Commercial solvers need their native headers, library and license.

For automatic discovery, place the SDK directories or symlinks under the repository's ignored `opt/` folder. Use the names `gurobi`, `highs`, `scip`, `clp`, `cbc`, `copt`, `cplex` and `mindopt`. Each entry should open directly to `include/` and `lib/`. Keep licenses in the vendor's user directory outside the checkout. For example, with `opt/copt` and a local license, run `python3 build.py --solver COPT --check`.

For COIN-OR, install CBC with CLP, OSI and the development files for their dependencies. On macOS, use `brew install cbc pkgconf`. Verify discovery with `pkg-config --modversion cbc clp`. For a custom prefix add the directories containing the `.pc` files to `PKG_CONFIG_PATH`. Select `CBC` or `CLP` at configure time.

| Backend | Additional CMake setting for a custom installation |
| --- | --- |
| HiGHS | `-Dhighs_DIR=/prefix/lib/cmake/highs` |
| SCIP | `-DSCIP_DIR=/prefix/lib/cmake/scip` |
| CLP / CBC | `-DCMAKE_PREFIX_PATH=/prefix` with pkg-config metadata |
| Gurobi | `-DGUROBI_ROOT=/path/to/gurobi/platform` |
| CPLEX | `-DCPLEX_ROOT=/path/to/CPLEX_Studio/cplex` |
| COPT | `-DCOPT_ROOT=/path/to/copt90` |
| MindOpt | `-DMINDOPT_ROOT=/path/to/mindopt/2.3.0/osx64-aarch` |

### Offline builds and licenses

Compiling and linking the test executable does not initialize the solver. To check a MindOpt installation without contacting a license service, stop after the build step.

```sh
cmake -S packages/common -B build/mindopt -DROUTEOPT_SOLVER=MINDOPT
cmake --build build/mindopt --config Release
```

Running the executable, CTest or `--check` initializes the solver. [MindOpt Community Edition](https://mindopt.tech/solver) uses online validation. For offline solves, request a [single-machine license](https://opt.aliyun.com/doc/mindopt/latest/en/html/installation/license.html) and install `mindopt.lic` in `~/mindopt/`. On macOS, point `opt/mindopt` at the platform folder. The vendor's `MINDOPT_HOME` can also point to its parent version folder. RouteOpt locates the MILP module beside the selected library and respects an existing `LIBMILP_PATH`.

### Running the interface test

For example, from the repository root run the following to test COPT without installing XGBoost, HGS or CVRPSEP.

```sh
COPT_HOME=/path/to/copt90 python3 build.py --solver COPT --check
```

The equivalent CMake workflow lets you specify a particular SDK. For CPLEX, COPT or MindOpt in a nonstandard layout, set both `<SOLVER>_INCLUDE_DIR` and `<SOLVER>_LIBRARY` to the header directory and the full library path. Use a fresh build directory after changing SDK versions.

```sh
cmake -S packages/common -B build/copt -DROUTEOPT_SOLVER=COPT -DCOPT_ROOT=/path/to/copt90
cmake --build build/copt --config Release
ctest --test-dir build/copt -C Release --output-on-failure
```

Running `python3 build.py --solver NAME` builds the CVRP dependencies and saves the selection in the ignored file `packages/common/solver.local`. New builds pick up this value. Explicit `-DROUTEOPT_SOLVER=NAME` overrides it. A fresh checkout defaults to Gurobi. Keep license files outside the repository.

## What the backends do

- **Gurobi, CPLEX, COPT, HiGHS and MindOpt** apply edits to a persistent native model. Adding columns or cuts, changing coefficients or bounds and reoptimizing all use the same handle. The engine retains its basis and other reusable state. An explicit branch or rollback copy owns an independent model. Commercial backends (**Gurobi, CPLEX, COPT, MindOpt**) execute requested `SOLVER_BARRIER` calls natively (preserving interior-point duals and barrier scalability under heavy cuts).
- **SCIP** keeps only the LPI during column generation. Changing variable types records the integer indices. The first integer solve transfers the current LP into SCIP once. Later edits update the same SCIP problem and LPI. Explicit copies start with their own LP and any available simplex basis. File import and integer export also use SCIP's native problem interface. When barrier is unavailable (e.g., SoPlex), `SOLVER_BARRIER` prints a one-time notice and uses warm-started dual simplex. Deleting or modifying temporary appended rows restores the pre-append simplex basis to keep strong-branching probes warm-started. If SoPlex returns `SCIP_LPERROR` or fails numerically on a stale basis, SCIP clears the LPI state once and retries with dual, then primal simplex.
- **CLP / CBC** uses a persistent CLP model for column generation. Requests for `SOLVER_BARRIER` print a one-time notice and use warm-started dual simplex directly so column generation and strong branching reuse the simplex basis without CLP's slow built-in Cholesky or uncrossed barrier basis corruption. Deleting or modifying temporary appended rows restores the pre-append simplex basis, bulk `changeCoeffs` updates (`>64` entries) rebuild CSC storage in one pass via `replaceMatrix` to avoid element-wise shifts, and on Windows CLP disables dense LAPACK factorization at `>=300` rows to avoid an upstream OpenBLAS `dgetrf_` segfault. The first integer solve hands the OSI solver to CBC. CBC manages its own search copies. Later edits reset the search and refresh branching objects if column indices or types change.
- **HiGHS** routes `SOLVER_BARRIER` to warm-started dual simplex (with a one-time notice) because standard HiGHS builds use single-threaded IPX without HiPO, which discards the simplex basis and is much slower on repeated CG and strong-branching LPs; `SOLVER_PRIMAL_SIMPLEX` stays on HiGHS primal simplex (`simplex_strategy = 4`). Deleting or modifying temporary appended rows restores the pre-append simplex basis, deletions accept arbitrary index order via masks, and bulk `changeCoeffs` updates (`>64` entries) rebuild CSC storage in one pass and restore the LP basis. If warm-started simplex ever returns `kUnknown`, HiGHS retries once from a clean state. MIP cutoff is enforced post-solve because HiGHS's `objective_bound` option does not prune MIP searches.
- **CPLEX** exposes the solution for statuses 5 and 115 as `SOLVER_SUBOPTIMAL`. Unscaled infeasibilities make these solutions unsuitable for proving a node optimal.
- **COPT** uses dual simplex for either simplex request. **MindOpt** sets variable types explicitly and retries a nonoptimal barrier LP with dual simplex unless interrupted or timed out.
- Configure defaults before calling `getEnv`. The non-Gurobi adapters copy the defaults at that point. Keep the HiGHS thread count consistent within a process because its scheduler is shared.
- Slack is RHS minus activity. Duals and reduced costs require an LP solution. Solution zero is the incumbent. Additional pool entries depend on the backend. Row and column extraction (`getConstraints`/`getVars` and their `X` variants) always returns sorted indices per vector. Call `updateModel()` after deleting rows or columns before modifying coefficients by post-deletion indices (Gurobi defers deletions until `updateModel()`). Bounded models never report `SOLVER_INF_OR_UNBD`; they resolve to `SOLVER_MIP_INFEASIBLE`. Use LP format to preserve maximization sense across solvers. Standard MPS writers such as CPLEX can negate the objective to express a maximization as minimization.
- Use continuous, binary and general integer variables with single-sided or equality rows. HiGHS, COPT, MindOpt, SCIP and CLP/CBC reject extended nonzero counts above `INT_MAX`. Gurobi and CPLEX use their native extended APIs.

## Verification

The [interface test](tests/solver_test.cpp) runs against the selected solver. It checks that the model handle stays fixed across eight rounds of adding columns and reoptimizing. It also covers row and column extraction, basis round trips, model copies, barrier, LP/MIP transitions, maximization, infeasibility, unboundedness, cutoff and MPS round trips.

After building the default CVRP application, run these commands from `packages/application/cvrp`. Set `ROUTEOPT_TEST_BINARY` if the executable lives outside `bin/cvrp`.

```sh
cmake --build build --config Release --target column_management_test label_snapshot_test
./bin/column_management_test
./bin/label_snapshot_test
python3 tests/test_singleton_columns.py -v
```

The suite checks both bounds, route cost, capacity and customer coverage. The expected optima are 173, 216, 949, 4074 and 15020. To exercise strong branching on A-n37-k6 alone, run `python3 tests/test_singleton_columns.py SingletonColumnsTest.test_strong_branching`. To check a size-limited installation, use `python3 tests/test_singleton_columns.py SingletonColumnsTest.test_solver_smoke`.

Local macOS ARM64 checks used Gurobi 13.0, HiGHS 1.15.1, SCIP 9.2.4, CLP 1.17.11 with CBC 2.10.13 and licensed COPT 9.0.1 for the CVRP suite. CPLEX 22.1 headers with the IBM 22.2 Community runtime passed the interface, column management and 173-cost checks. The larger cases exceeded the Community limit (1016). COPT also needed a license for the largest case (code 4).

The persistent MindOpt 2.3.0 adapter compiled and linked offline. Its runtime checks are pending a local license. Community Edition timings from the earlier adapter do not validate this implementation.
