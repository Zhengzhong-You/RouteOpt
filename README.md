# RouteOpt 2.0

Welcome to **RouteOpt 2.0** – the latest, state-of-the-art optimization framework that is now free for use! We are excited to introduce this new version, designed to deliver enhanced performance, flexibility, and ease-of-use for solving complex routing and optimization problems.

## Choose an LP and MIP solver

**Start with [HiGHS](https://github.com/ERGO-Code/HiGHS/releases/latest)** for an open-source build with no license setup. Gurobi remains the default. One selection controls both LP and integer solves. Each build uses only the selected solver SDK and keeps its native model alive across column generation iterations.

From the repository root, run a real LP and MIP before building CVRP. The check needs CMake, a C++ compiler, the selected solver libraries and a working license where required. It runs in a temporary directory and leaves your solver choice unchanged.

```sh
python3 build.py --list-solvers
# On macOS, install HiGHS with brew install highs
python3 build.py --solver HIGHS --check
```

A working installation prints `100% tests passed`. The test checks LP duals, reduced costs, basis reuse, sparse edits and an LP with optimum 3 whose binary optimum is 5.

| Official downloads and licenses | `--solver` | Required native libraries | Verified on macOS ARM64 |
| --- | --- | --- | --- |
| [HiGHS](https://github.com/ERGO-Code/HiGHS/releases/latest) | `HIGHS` | HiGHS | LP, MIP and CVRP |
| [SCIP](https://www.scipopt.org/#download) | `SCIP` | SCIP | LP, MIP and CVRP |
| [COIN-OR CLP](https://github.com/coin-or/Clp) / [CBC](https://github.com/coin-or/Cbc) | `CBC` or `CLP` | CLP for LP, CBC for MIP | LP, MIP and CVRP |
| [Gurobi](https://www.gurobi.com/product/download-center/) | `GUROBI` | Gurobi | LP, MIP and CVRP |
| [COPT](https://copt.shanshu.ai/copt) | `COPT` | COPT | LP, MIP and CVRP with a license |
| [IBM CPLEX](https://www.ibm.com/support/pages/node/138207) | `CPLEX` | CPLEX | LP, MIP and small CVRP only, Community Edition size limit |
| [MindOpt](https://mindopt.tech/solver) | `MINDOPT` | MindOpt | Compiled and linked only. Native adapter awaits offline validation |

RouteOpt automatically detects native SDKs under `opt/<solver>` in the repository, such as `opt/highs` or `opt/copt`. Symlinks work too. For a custom installation use `CMAKE_PREFIX_PATH` for HiGHS/SCIP or the vendor's `GUROBI_HOME`, `CPLEX_HOME`, `COPT_HOME` or `MINDOPT_HOME`. [Configuration, test cases and backend limitations](packages/common/solver_interface/README.md).

For COIN-OR on macOS, run `brew install cbc pkgconf` and then `python3 build.py --solver CBC --check`. Both `CLP` and `CBC` select the same backend.

### Build and run CVRP

```sh
python3 build.py --solver HIGHS
cmake -S packages/application/cvrp -B packages/application/cvrp/build -DROUTEOPT_SOLVER=HIGHS
cmake --build packages/application/cvrp/build --config Release --parallel 4
cd packages/application/cvrp
./bin/cvrp tests/data/tiny-n9-k3.vrp
```

The example should report **LB = UB = 173**. With a multi-configuration generator, look for the binary under `bin/Release`. To change solvers after building dependencies, rerun the two CMake commands with the new `ROUTEOPT_SOLVER` value.

### Important Notice

If you have any questions about using this repository — not just bug reports — feel free to open an issue. We typically respond within one day. However, before submitting, please check whether a similar issue has already been raised or resolved.

Additionally, using AI-assisted coding tools such as **Claude Code** can significantly improve your understanding and navigation of this repository. Even I use such tools to facilitate code exploration (this codebase is quite extensive, and my memory isn’t perfect sometimes!).  

Have fun exploring **RouteOpt 2.0**!

## Introduction

RouteOpt 2.0 has been meticulously developed to address a wide range of optimization challenges, including the Capacitated Vehicle Routing Problem (CVRP) and the Vehicle Routing Problem with Time Windows (VRPTW). With an improved branching module, modular architecture, and advanced solver integration, RouteOpt 2.0 empowers you to build custom solvers with unparalleled efficiency.

### Key Features

- **Enhanced Branching Module:** Leverage sophisticated branching strategies and unified interfaces that seamlessly integrate multiple optimization solvers.
- **Modular Architecture:** Enjoy a flexible framework where modules are easily extended or replaced to suit your specific problem requirements.
- **Detailed Documentation:** Access comprehensive and powerful documentation to guide you through every aspect of RouteOpt 2.0.
- **Improved Performance:** Experience significant performance improvements and scalability for large, complex problem instances.

## Getting Started

To get started with RouteOpt 2.0, clone the repository and follow our installation instructions provided in the documentation. Whether you are a researcher or a practitioner, our guides and examples will help you quickly harness the full potential of RouteOpt 2.0.

**Supported platforms:** macOS, Windows, and Linux.

## Licensing and Solver Dependencies

RouteOpt is released under the GNU General Public License v3 (GPLv3).
RouteOpt uses external open-source and commercial LP and MIP solvers through a common interface.
These solvers are not distributed with RouteOpt and must be obtained separately under their respective licenses.
Users are responsible for ensuring that their use of any third-party solver complies with the solver vendor's terms.
The adapter-based design enables adding or substituting solver backends without modifying the core RouteOpt code.

## Updates

## 1) Update on XGBoost Compatibility

The latest XGBoost (v3.0.4) does not support models built with older versions such as v2.0.0. To avoid compatibility issues, please reinstall XGBoost. The simplest way to rebuild is to remove the old folder and run the build script again:

```bash
cd /RouteOpt/packages/external
rm -rf xgb
cd /RouteOpt
python3 build.py
```

For new users, simply run `build.py`. The script will automatically pull XGBoost v2.0.0 from the official repository. We apologize for any inconvenience.

## 2) RouteOpt 2.0 Parameter Management

All key parameters for RouteOpt 2.0 are stored in the `xxx_macro.hpp` files. However, modifying these parameters manually may be inconvenient. Therefore, we now provide a Python script that helps you easily update these parameters.

We have added a `templates` folder under `packages/application/cvrp/`, which contains three `.txt` template files. You can modify these templates according to your needs. A sample template file looks like this:

```angular2html
app_type APPLICATION_TYPE::CVRP            // Specifies CVRP application type
ml_type  ML_TYPE::ML_USE_MODEL             // Use 2LBB method
IF_WRITE_NODE_OUT false                    // Do not write node output
NODE_MEMORY_ROUTE_LENGTH 20                // Use arc-memory-based rank-1 cuts if avg. route length > 20
IF_USE_STAB false                          // Do not use stabilization techniques
TIME_LIMIT 3600                            // Time limit set to 3600 seconds
````

If you encounter memory-related issues, refer to the troubleshooting section in our documentation and manually adjust parameters. Alternatively, you can add:

```angular2html
LABEL_ASSIGN 800000
```

in your template file to set a smaller memory request.

After editing your template file (`xxx.txt`), navigate to the CVRP application directory:

```bash
cd RouteOpt/packages/application/cvrp/
```

Then run:

```bash
python3 inspect_code.py xxx.txt
```
Your code will now compile with the updated parameters.


**Note:**  
This Python script can only modify key parameters initialized with braces `{}` in the code, for example:

```cpp
constexpr double ArcEliminationTimeIncreased = 20;
constexpr double HardTimeThresholdInAllEnumeration = 50;
constexpr int LABEL_ASSIGN{1600000};
````

Parameters initialized using an equals sign `=` (such as `constexpr double parameter = value;`) are not modifiable by this script.

If you find parameters that should be adjustable but currently aren't, please feel free to open an issue or submit a pull request.

## Documentation

For powerful and detailed documentation, please visit our [RouteOpt Documentation](https://Zhengzhong-You.github.io/RouteOpt-Docs/
). Here, you will find step-by-step guides, API references, and tutorials covering every module of RouteOpt 2.0.

## Migration Notice

**Important:** RouteOpt 1.0 has been removed. All features and improvements have been integrated into RouteOpt 2.0.  
For users previously working with RouteOpt 1.0, please note that the repository has been moved to a new location:

- **RouteOpt1.0 Repository:** [RouteOpt1.0 Repository](https://github.com/Zhengzhong-You/RouteOpt1).

We strongly encourage all users to migrate to RouteOpt 2.0 to take advantage of the latest advancements.

## Community and Support

We welcome contributions, feedback, and community involvement. If you encounter any issues or have suggestions for improvements, please open an issue or submit a pull request. Join our community discussions to share your experiences and collaborate with fellow users.

---

Thank you for choosing **RouteOpt 2.0**. We hope you find it as powerful and intuitive as we do. Happy optimizing!
