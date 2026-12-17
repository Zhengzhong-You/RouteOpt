#!/usr/bin/env python3
import argparse
from pathlib import Path
import os
import sys
import glob
import subprocess
import multiprocessing
import shutil
import tempfile

SOLVERS = {
    "HIGHS": "https://github.com/ERGO-Code/HiGHS/releases/latest",
    "SCIP": "https://www.scipopt.org/#download",
    "CLP": "https://github.com/coin-or/Clp",
    "CBC": "https://github.com/coin-or/Cbc",
    "GUROBI": "https://www.gurobi.com/product/download-center/",
    "CPLEX": "https://www.ibm.com/support/pages/node/138207",
    "COPT": "https://copt.shanshu.ai/copt",
    "MINDOPT": "https://mindopt.tech/solver",
}


def run_cmd(cmd, cwd=None):
    proc = subprocess.run(
        cmd, shell=True, cwd=cwd,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    )
    if proc.returncode != 0:
        print(f"Error in: {cmd}\n{proc.stderr}")
        sys.exit(1)
    return proc.stdout


def cpu_jobs():
    try:
        n = multiprocessing.cpu_count()
        return n if n and n > 0 else 4
    except Exception:
        return 4


def is_macos():
    return sys.platform == "darwin"


def is_windows():
    return os.name == "nt"


def rm_rf(path):
    if os.path.isdir(path):
        shutil.rmtree(path)
    elif os.path.exists(path):
        os.remove(path)


def rm_rf_many(paths, cwd=None):
    base = cwd or os.getcwd()
    for rel in paths:
        rm_rf(os.path.join(base, rel))


def has_gurobi_libs(path, exts):
    lib_dir = os.path.join(path, "lib")
    if not os.path.isdir(lib_dir):
        return False
    patterns = []
    for ext in exts:
        if ext == ".lib":
            patterns.append(f"gurobi[0-9]*{ext}")
            patterns.append(f"libgurobi[0-9]*{ext}")
        else:
            patterns.append(f"libgurobi[0-9]*{ext}")
    for pattern in patterns:
        if glob.glob(os.path.join(lib_dir, pattern)):
            return True
    return False


def is_gurobi_root(path, exts=None):
    if not (
        os.path.isdir(path)
        and os.path.isdir(os.path.join(path, "lib"))
        and os.path.isfile(os.path.join(path, "include", "gurobi_c.h"))
    ):
        return False
    if exts is None:
        return True
    return has_gurobi_libs(path, exts)


def resolve_gurobi_root(gurobi_path):
    if is_macos():
        exts = (".dylib", ".a")
        preferred = ("macos_universal2", "macos_arm64", "macosx_arm64", "mac64")
    elif is_windows():
        exts = (".lib",)
        preferred = ("win64",)
    else:
        exts = (".so", ".a")
        preferred = ("linux64", "linux_arm64", "win64")

    if is_gurobi_root(gurobi_path, exts):
        return gurobi_path

    # Common platform subfolders under a versioned root.
    for sub in preferred:
        candidate = os.path.join(gurobi_path, sub)
        if is_gurobi_root(candidate, exts):
            return candidate

    # Fallback: scan one level deep for a folder that looks like a Gurobi root.
    if os.path.isdir(gurobi_path):
        for entry in os.listdir(gurobi_path):
            candidate = os.path.join(gurobi_path, entry)
            if is_gurobi_root(candidate, exts):
                return candidate

    return None


def update_cmake(gurobi_path, solver="GUROBI"):
    # Keep machine-specific defaults out of tracked CMake files.
    with open(os.path.join("packages", "common", "solver.local"), "w", encoding="utf-8") as f:
        print(solver, file=f)
        if gurobi_path:
            print(Path(gurobi_path).resolve().as_posix(), file=f)


def ensure_xgboost_version(ext_dir, version_tag):
    xgb_dir = os.path.join(ext_dir, "xgb")
    repo_url = "https://github.com/dmlc/xgboost"

    if not os.path.exists(xgb_dir):
        run_cmd(f'git clone --recursive --branch {version_tag} {repo_url} xgb', cwd=ext_dir)
        run_cmd('git submodule update --init --recursive', cwd=xgb_dir)
        return xgb_dir

    if not os.path.exists(os.path.join(xgb_dir, ".git")):
        run_cmd('rm -rf xgb', cwd=ext_dir)
        run_cmd(f'git clone --recursive --branch {version_tag} {repo_url} xgb', cwd=ext_dir)
        run_cmd('git submodule update --init --recursive', cwd=xgb_dir)
        return xgb_dir

    run_cmd('git fetch --tags --prune', cwd=xgb_dir)
    run_cmd(f'git checkout {version_tag}', cwd=xgb_dir)
    run_cmd('git submodule sync --recursive', cwd=xgb_dir)
    run_cmd('git submodule update --init --recursive', cwd=xgb_dir)
    return xgb_dir


def choose_generator():
    # Prefer Ninja if available; otherwise use Unix Makefiles
    if shutil.which("ninja"):
        return 'Ninja'
    if is_windows():
        if shutil.which("nmake"):
            return 'NMake Makefiles'
        # Fall back to the default VS generator if available
        return 'Visual Studio 17 2022'
    return 'Unix Makefiles'


def cmake_configure(src_dir, build_dir, extra_flags=""):
    os.makedirs(build_dir, exist_ok=True)
    gen = choose_generator()
    # CMake 4.x can fail on projects that set an old minimum; raise the policy floor.
    policy_flag = "-DCMAKE_POLICY_VERSION_MINIMUM=3.5"
    toolchain = os.environ.get("CMAKE_TOOLCHAIN_FILE")
    toolchain_flag = f'-DCMAKE_TOOLCHAIN_FILE="{toolchain}"' if toolchain else ""
    cmd = (
        f'cmake -B "{build_dir}" -S "{src_dir}" -DCMAKE_BUILD_TYPE=RelWithDebInfo '
        f'{policy_flag} {toolchain_flag} -G "{gen}" {extra_flags}'
    )
    run_cmd(cmd)


def cmake_build(build_dir, target=None, jobs=None):
    j = jobs or cpu_jobs()
    tgt = f' --target {target}' if target else ''
    run_cmd(f'cmake --build "{build_dir}"{tgt} -j {j}')


def build_xgboost(xgb_dir):
    # Clean and configure
    rm_rf_many(["build", "bin"], cwd=xgb_dir)
    xgb_flags = []
    if is_macos():
        # OpenMP is mainly for XGBoost training; this build does not train models,
        # so we do not require libomp to be installed here.
        xgb_flags.append("-DUSE_OPENMP=OFF")
    cmake_configure(xgb_dir, os.path.join(xgb_dir, "build"), " ".join(xgb_flags))
    # Build (generator-agnostic)
    cmake_build(os.path.join(xgb_dir, "build"))


def build_hgs():
    hgs_dir = os.path.join("packages", "application", "cvrp", "lib", "hgs")
    rm_rf_many(["lib", "build"], cwd=hgs_dir)
    os.makedirs(os.path.join(hgs_dir, "build"), exist_ok=True)
    cmake_configure(hgs_dir, os.path.join(hgs_dir, "build"))
    # Use cmake --build to be generator-agnostic; install target where available
    cmake_build(os.path.join(hgs_dir, "build"))
    cmake_build(os.path.join(hgs_dir, "build"), target="install")


def build_cvrpsep():
    cvrpsep_dir = os.path.join("packages", "external", "cvrpsep")
    if shutil.which("make") and not is_windows():
        run_cmd("rm -rf dep obj", cwd=cvrpsep_dir)
        run_cmd("make -j {}".format(cpu_jobs()), cwd=cvrpsep_dir)
        return

    rm_rf_many(["build", "obj"], cwd=cvrpsep_dir)
    build_dir = os.path.join(cvrpsep_dir, "build")
    cmake_configure(cvrpsep_dir, build_dir)
    cmake_build(build_dir)


def main():
    parser = argparse.ArgumentParser(description="Build RouteOpt dependencies")
    parser.add_argument("--list-solvers", action="store_true", help="Show official download and license pages")
    parser.add_argument("--solver", type=str.upper, default="GUROBI", choices=SOLVERS)
    parser.add_argument("--check", action="store_true",
                        help="Compile and run the LP/MIP test only, without building CVRP")
    args = parser.parse_args()
    if args.list_solvers:
        for name, url in SOLVERS.items():
            print(f"{name:<9} {url}")
        print("CLP and CBC select the same backend (CLP for LP, CBC for MIP).")
        print("Install the selected solver SDK. Use --solver NAME --check to build and run the LP/MIP test.")
        return
    solver = args.solver
    if args.check:
        print(f"Checking {solver}  {SOLVERS[solver]}", flush=True)
        with tempfile.TemporaryDirectory() as build:
            subprocess.run(["cmake", "-S", "packages/common", "-B", build,
                            f"-DROUTEOPT_SOLVER={solver}", "-DCMAKE_BUILD_TYPE=Release"], check=True)
            subprocess.run(["cmake", "--build", build, "--config", "Release", "--parallel", "2"], check=True)
            sys.exit(subprocess.call(["ctest", "-C", "Release", "--output-on-failure"], cwd=build))

    gurobi_root = None
    if solver == "GUROBI":
        gurobi_path = os.getenv("GUROBI_ROOT") or os.getenv("GUROBI_HOME")
        if not gurobi_path and is_gurobi_root("opt/gurobi"):
            gurobi_path = "opt/gurobi"
        if not gurobi_path:
            gurobi_path = input("Enter Gurobi installation path: ").strip()
        if not os.path.exists(gurobi_path):
            print("Gurobi path does not exist. Exiting.")
            sys.exit(1)
        gurobi_root = resolve_gurobi_root(gurobi_path)
        if not gurobi_root:
            print("Gurobi root not found. Please provide the platform folder (e.g., linux64 or macos_universal2).")
            sys.exit(1)

    XGB_VERSION = "v2.0.0"
    ext_dir = os.path.join("packages", "external")
    os.makedirs(ext_dir, exist_ok=True)

    xgb_dir = ensure_xgboost_version(ext_dir, XGB_VERSION)
    build_xgboost(xgb_dir)
    build_hgs()
    build_cvrpsep()

    update_cmake(gurobi_root, solver)
    print(f"Next: cmake -S packages/application/cvrp -B packages/application/cvrp/build -DROUTEOPT_SOLVER={solver}")


if __name__ == '__main__':
    main()
