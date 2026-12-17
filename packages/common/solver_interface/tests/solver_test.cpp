/*
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#include "solver.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <stdexcept>
#include <vector>

using namespace RouteOpt;

#define REQUIRE(expr) do { if (!(expr)) throw std::runtime_error(#expr); } while (false)
static void near(double value, double expected) {
    if (!(std::abs(value - expected) < 1e-6))
        throw std::runtime_error(std::to_string(value) + " != " + std::to_string(expected));
}

static void optimal(Solver &s, double expected) {
    int status;
    SAFE_SOLVER(s.getStatus(&status))
    REQUIRE(status == SOLVER_OPTIMAL);
    double obj;
    SAFE_SOLVER(s.getObjVal(&obj))
    near(obj, expected);
}

static void columnGeneration(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    double cost = 10, one = 1;
    int row = 0;
    SAFE_SOLVER(s.newModel("cg", 1, &cost, nullptr, nullptr, nullptr, nullptr))
    SAFE_SOLVER(s.addConstraint(1, &row, &one, SOLVER_GREATER_EQUAL, 1, nullptr))
    auto *original = s.model;
    SAFE_SOLVER(s.reoptimize())
    for (int round = 1; round <= 8; ++round) {
        double price;
        SAFE_SOLVER(s.getDual(0, 1, &price))
        near(price, cost);
        cost -= 1;
        SAFE_SOLVER(s.addVar(1, &row, &one, cost, 0, SOLVER_INFINITY, SOLVER_CONTINUOUS, nullptr))
        SAFE_SOLVER(s.updateModel())
        SAFE_SOLVER(s.reoptimize(SOLVER_PRIMAL_SIMPLEX))
        REQUIRE(s.model == original);
        optimal(s, cost);
        double reduced;
        SAFE_SOLVER(s.getRC(round-1, 1, &reduced))
        near(reduced, 1);
    }
    int remove[]{1, 4, 7};
    SAFE_SOLVER(s.delVars(3, remove))
    SAFE_SOLVER(s.updateModel())
    SAFE_SOLVER(s.reoptimize())
    REQUIRE(s.model == original);
    optimal(s, 2);
    SAFE_SOLVER(s.freeModel())
}

static void master(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    SAFE_SOLVER(s.newModel("master", 0, nullptr, nullptr, nullptr, nullptr, nullptr))
    char senses[]{SOLVER_GREATER_EQUAL, SOLVER_LESS_EQUAL};
    double rhs[]{3, 4};
    SAFE_SOLVER(s.addConstraints(2, 0, nullptr, nullptr, nullptr, senses, rhs, nullptr))
    size_t start[]{0, 2};
    int index[]{0, 1, 0, 1};
    double val[]{2, 1, 1, 1}, obj[]{2, 3};
    SAFE_SOLVER(s.XaddVars(2, 4, start, index, val, obj, nullptr, nullptr, nullptr, nullptr))
    SAFE_SOLVER(s.updateModel())
    SAFE_SOLVER(s.reoptimize())
    optimal(s, 3);
    double x[2], pi[2], rc[2], slack[2];
    SAFE_SOLVER(s.getX(0, 2, x))
    SAFE_SOLVER(s.getDual(0, 2, pi))
    SAFE_SOLVER(s.getRC(0, 2, rc))
    SAFE_SOLVER(s.getSlack(0, 2, slack))
    near(x[0], 1.5); near(x[1], 0);
    near(pi[0], 1); near(pi[1], 0);
    near(rc[0], 0); near(rc[1], 2);
    near(slack[0], 0); near(slack[1], 2.5);
    int vb[2], cb[2];
    SAFE_SOLVER(s.getVBasis(0, 2, vb))
    SAFE_SOLVER(s.getCBasis(0, 2, cb))
    REQUIRE(vb[0] == 0 && vb[1] == -1 && cb[0] == -1 && cb[1] == 0);
    SAFE_SOLVER(s.setVBasis(0, 2, vb))
    SAFE_SOLVER(s.setCBasis(0, 2, cb))
    SAFE_SOLVER(s.reoptimize(SOLVER_PRIMAL_SIMPLEX))
    optimal(s, 3);
    size_t nz, offsets[2];
    int indices[4];
    double values[4];
    SAFE_SOLVER(s.XgetVars(&nz, nullptr, nullptr, nullptr, 0, 2))
    REQUIRE(nz == 4);
    SAFE_SOLVER(s.XgetVars(&nz, offsets, indices, values, 0, 2))
    REQUIRE(nz == 4 && offsets[1] == 2 && indices[1] == 1);
    SAFE_SOLVER(s.XgetConstraints(&nz, nullptr, nullptr, nullptr, 0, 1))
    REQUIRE(nz == 2);
    SAFE_SOLVER(s.XgetConstraints(&nz, offsets, indices, values, 0, 1))
    REQUIRE(nz == 2 && indices[0] == 0 && indices[1] == 1);
    near(values[0], 2);
    Solver child{};
    child.getSolver(&s);
    REQUIRE(child.model != s.model);
    SAFE_SOLVER(child.addVar(2, index, val, 1, 0, SOLVER_INFINITY, SOLVER_CONTINUOUS, nullptr))
    SAFE_SOLVER(child.reoptimize(SOLVER_PRIMAL_SIMPLEX))
    optimal(child, 1.5);
    int col = 2, row = 1;
    SAFE_SOLVER(child.delVars(1, &col))
    SAFE_SOLVER(child.delConstraints(1, &row))
    SAFE_SOLVER(child.updateModel())
    SAFE_SOLVER(child.getNumCol(&col))
    SAFE_SOLVER(child.getNumRow(&row))
    REQUIRE(col == 2 && row == 1);
    double cost = 1, coeff = 3, v;
    row = 0; col = 1;
    SAFE_SOLVER(child.changeObj(1, 1, &cost))
    SAFE_SOLVER(child.XchangeCoeffs(1, &row, &col, &coeff))
    char eq = SOLVER_EQUAL;
    SAFE_SOLVER(child.setRhs(0, 1, &eq, rhs))
    SAFE_SOLVER(child.updateModel())
    SAFE_SOLVER(child.getCoeff(0, 1, v))
    near(v, 3);
    SAFE_SOLVER(child.getSense(0, 1, senses))
    REQUIRE(senses[0] == eq);
    SAFE_SOLVER(child.getObj(1, 1, &v))
    near(v, 1);
    SAFE_SOLVER(child.setEnvCrossOver(SOLVER_CROSSOVER_DOWN))
    SAFE_SOLVER(child.reoptimize(SOLVER_BARRIER))
    optimal(child, 1);
    SAFE_SOLVER(child.setColUpper(1, 0))
    SAFE_SOLVER(child.setColLower(0, 0.5))
    SAFE_SOLVER(child.reoptimize())
    optimal(child, 3);
    SAFE_SOLVER(child.removeColUpper(1))
    SAFE_SOLVER(child.removeColLower(0))
    SAFE_SOLVER(child.updateModel())
    SAFE_SOLVER(child.getColUpper(1, &v))
    REQUIRE(v >= SOLVER_INFINITY);
    SAFE_SOLVER(child.getColLower(0, &v))
    REQUIRE(v <= -SOLVER_INFINITY);
    SAFE_SOLVER(child.freeModel())

    // Same matrix, now binary. An LP relaxation would incorrectly return 3.
    char binary[]{SOLVER_BINARY, SOLVER_BINARY};
    SAFE_SOLVER(s.setVTypeArray(0, 2, binary))
    SAFE_SOLVER(s.mipOptimize())
    optimal(s, 5);
    int count;
    SAFE_SOLVER(s.getSolCount(&count))
    REQUIRE(count >= 1);
    SAFE_SOLVER(s.getObjFromPool(0, &v))
    near(v, 5);
    SAFE_SOLVER(s.getSolFromPool(0, 0, 2, x))
    near(x[0], 1); near(x[1], 1);
    SAFE_SOLVER(s.getSlack(0, 2, slack))
    near(slack[0], 0); near(slack[1], 2);
    SAFE_SOLVER(s.setEnvCutoff(4))
    SAFE_SOLVER(s.mipOptimize())
    int status;
    SAFE_SOLVER(s.getStatus(&status))
    REQUIRE(status == SOLVER_CUTOFF || status == SOLVER_MIP_INFEASIBLE);
    SAFE_SOLVER(s.setEnvCutoff(SOLVER_INFINITY))
    char continuous[]{SOLVER_CONTINUOUS, SOLVER_CONTINUOUS};
    SAFE_SOLVER(s.setVTypeArray(0, 2, continuous))
    SAFE_SOLVER(s.reoptimize())
    optimal(s, 3);
    SAFE_SOLVER(s.freeModel())
}

static void maximization(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    double costs[]{1, 3};
    SAFE_SOLVER(s.newModel("max", 2, costs, nullptr, nullptr, nullptr, nullptr))
    SAFE_SOLVER(s.setModelSense(SOLVER_MAX_SENSE))
    size_t start[]{0, 2, 4};
    int index[]{0, 1, 0, 1, 1};
    double values[]{2, 1, 1, 1, 1}, rhs[]{4, 1, 1};
    char senses[]{SOLVER_LESS_EQUAL, SOLVER_GREATER_EQUAL, SOLVER_LESS_EQUAL};
    SAFE_SOLVER(s.XaddConstraints(3, 5, start, index, values, senses, rhs, nullptr))
    SAFE_SOLVER(s.setEnvMethod(SOLVER_PRIMAL_SIMPLEX))
    SAFE_SOLVER(s.reoptimize(SOLVER_DUAL_SIMPLEX))
    optimal(s, 4.5);
    int method, threads;
    SAFE_SOLVER(s.getEnvMethod(&method))
    SAFE_SOLVER(s.getThreads(&threads))
    REQUIRE(method == SOLVER_PRIMAL_SIMPLEX && threads == 1);
    double dual[3], slack;
    SAFE_SOLVER(s.getDual(0, 3, dual))
    near(dual[0], 0.5); near(dual[1], 0); near(dual[2], 2.5);
    SAFE_SOLVER(s.getSlack(1, 1, &slack))
    near(slack, -1.5);
    double bound = 2;
    SAFE_SOLVER(s.setRhs(2, 1, &bound))
    SAFE_SOLVER(s.optimize())
    optimal(s, 7);
    int nz = 0;
    SAFE_SOLVER(s.getVars(&nz, nullptr, nullptr, nullptr, 1, 1))
    REQUIRE(nz == 3);
    SAFE_SOLVER(s.freeModel())
}

static void binaryOnly(Solver &environment) {
    // The relaxation is 1.5 even with the [0,1] bounds, so dropping B changes the answer.
    Solver s{};
    s.getEnv(&environment);
    double cost[]{1, 1}, upper[]{1, 1};
    char types[]{SOLVER_BINARY, SOLVER_BINARY};
    SAFE_SOLVER(s.newModel("binary", 2, cost, nullptr, upper, types, nullptr))
    int columns[]{0, 1};
    double values[]{2, 2};
    SAFE_SOLVER(s.addConstraint(2, columns, values, SOLVER_LESS_EQUAL, 3, nullptr))
    SAFE_SOLVER(s.setModelSense(SOLVER_MAX_SENSE))
    SAFE_SOLVER(s.mipOptimize())
    optimal(s, 1);
    SAFE_SOLVER(s.setEnvCutoff(2))
    SAFE_SOLVER(s.mipOptimize())
    int status;
    SAFE_SOLVER(s.getStatus(&status))
    REQUIRE(status == SOLVER_CUTOFF || status == SOLVER_MIP_INFEASIBLE);
    SAFE_SOLVER(s.setEnvCutoff(SOLVER_INFINITY))
    SAFE_SOLVER(s.mipOptimize())
    optimal(s, 1);
    SAFE_SOLVER(s.freeModel())
}

static void integerEdits(Solver &environment) {
    Solver s{}, child{};
    s.getEnv(&environment);
    double cost[]{2, 3}, a[]{1, 1};
    int cols[]{0, 1}, row = 0;
    SAFE_SOLVER(s.newModel("edits", 2, cost, nullptr, nullptr, nullptr, nullptr))
    SAFE_SOLVER(s.addConstraint(2, cols, a, SOLVER_GREATER_EQUAL, 1.5, nullptr))
    SAFE_SOLVER(s.updateModel())
    int nz, start, index[2];
    double rowValues[2];
    SAFE_SOLVER(s.getConstraints(&nz, &start, index, rowValues, 0, 1))
    REQUIRE(nz == 2);
    double replacement = 2;
    SAFE_SOLVER(s.changeCoeffs(1, &row, cols, &replacement))
    SAFE_SOLVER(s.updateModel())
    SAFE_SOLVER(s.getConstraints(&nz, &start, index, rowValues, 0, 1))
    REQUIRE(nz == 2);
    near(rowValues[index[0] == 0 ? 0 : 1], replacement);
    SAFE_SOLVER(s.changeCoeffs(1, &row, cols, a))
    SAFE_SOLVER(s.reoptimize())
    optimal(s, 3);
    char binary[]{SOLVER_BINARY, SOLVER_BINARY};
    SAFE_SOLVER(s.setVTypeArray(0, 2, binary))
    SAFE_SOLVER(s.updateModel())
#if SOLVER_TYPE == 5 || SOLVER_TYPE == 6
    // Type changes must invalidate the LP solution before a MIP handle exists.
    double stale;
    REQUIRE(s.getObjVal(&stale) != 0);
    REQUIRE(s.getX(0, 1, &stale) != 0);
#endif
    child.getSolver(&s);
    double rhs = 1;
    SAFE_SOLVER(child.setRhs(0, 1, &rhs))
    SAFE_SOLVER(child.optimize())
    optimal(child, 2);
    SAFE_SOLVER(child.freeModel())
    SAFE_SOLVER(s.mipOptimize())
    optimal(s, 5);
    SAFE_SOLVER(s.setRhs(0, 1, &rhs))
    SAFE_SOLVER(s.addVar(1, &row, &replacement, 1, 0, 1, SOLVER_BINARY, nullptr))
    SAFE_SOLVER(s.mipOptimize())
    optimal(s, 1);
    int added = 2;
    SAFE_SOLVER(s.delVars(1, &added))
    SAFE_SOLVER(s.setColUpper(0, 0))
    SAFE_SOLVER(s.mipOptimize())
    optimal(s, 3);
    SAFE_SOLVER(s.freeModel())
}

static void integerColumns(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    SAFE_SOLVER(s.newModel("integer", 0, nullptr, nullptr, nullptr, nullptr, nullptr))
    int row = 0;
    double one = 1, two = 2;
    char binary = SOLVER_BINARY;
    size_t beg = 0;
    SAFE_SOLVER(s.addConstraint(0, nullptr, nullptr, SOLVER_LESS_EQUAL, 3, nullptr))
    SAFE_SOLVER(s.XaddVars(1, 1, &beg, &row, &one, &one, nullptr, nullptr, &binary, nullptr))
    SAFE_SOLVER(s.addVar(1, &row, &two, 4, 0, SOLVER_INFINITY, SOLVER_INTEGER, nullptr))
    SAFE_SOLVER(s.setModelSense(SOLVER_MAX_SENSE))
    SAFE_SOLVER(s.setEnvTimeLimit(60))
    SAFE_SOLVER(s.optimize())
    optimal(s, 5);
    // Standard MPS writers such as CPLEX convert maximization to minimization.
    const char *file = "routeopt-test.lp";
    REQUIRE(!std::filesystem::exists(file));
    SAFE_SOLVER(s.write(file))
    REQUIRE(std::filesystem::exists(file));
    SAFE_SOLVER(s.freeModel())
    SAFE_SOLVER(s.readModel(file))
    std::remove(file);
    SAFE_SOLVER(s.optimize())
    optimal(s, 5);
    SAFE_SOLVER(s.setModelSense(SOLVER_MIN_SENSE))
    double costs[]{-1, -4};
    SAFE_SOLVER(s.changeObj(0, 2, costs))
    SAFE_SOLVER(s.updateModel())
    file = "routeopt-test.mps";
    REQUIRE(!std::filesystem::exists(file));
    SAFE_SOLVER(s.write(file))
    REQUIRE(std::filesystem::exists(file));
    SAFE_SOLVER(s.freeModel())
    SAFE_SOLVER(s.readModel(file))
    std::remove(file);
    SAFE_SOLVER(s.optimize())
    optimal(s, -5);
    SAFE_SOLVER(s.freeModel())
}

static void statuses(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    double cost = -1;
    SAFE_SOLVER(s.newModel("statuses", 1, &cost, nullptr, nullptr, nullptr, nullptr))
    int col = 0, status;
    double v = 1;
    SAFE_SOLVER(s.addConstraint(1, &col, &v, SOLVER_LESS_EQUAL, -1, nullptr))
    SAFE_SOLVER(s.optimize())
    SAFE_SOLVER(s.getStatus(&status))
    REQUIRE(status == SOLVER_MIP_INFEASIBLE || status == SOLVER_INF_OR_UNBD);
    int count;
    SAFE_SOLVER(s.getSolCount(&count))
    REQUIRE(count == 0);
    SAFE_SOLVER(s.delConstraints(1, &col))
    SAFE_SOLVER(s.optimize())
    SAFE_SOLVER(s.getStatus(&status))
    REQUIRE(status == SOLVER_UNBOUNDED || status == SOLVER_INF_OR_UNBD);
    SAFE_SOLVER(s.freeModel())

    // A bounded binary MIP cannot be unbounded, so infeasible models must not report INF_OR_UNBD.
    double binCost[]{1, 1};
    char binType[]{SOLVER_BINARY, SOLVER_BINARY};
    SAFE_SOLVER(s.newModel("bounded_inf", 2, binCost, nullptr, nullptr, binType, nullptr))
    int cols[]{0, 1};
    double ones[]{1, 1};
    SAFE_SOLVER(s.addConstraint(2, cols, ones, SOLVER_GREATER_EQUAL, 3, nullptr))
    SAFE_SOLVER(s.mipOptimize())
    SAFE_SOLVER(s.getStatus(&status))
    REQUIRE(status == SOLVER_MIP_INFEASIBLE);
    SAFE_SOLVER(s.freeModel())
}

static void sortedMatrixAfterDeletes(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    SAFE_SOLVER(s.newModel("sorted_matrix", 0, nullptr, nullptr, nullptr, nullptr, nullptr))
    // Build a 60-column, 4-row model so both small (<=32) and large (>32) rows are tested after deletions.
    constexpr int nCols = 60, nRows = 4;
    char senses[nRows]{SOLVER_EQUAL, SOLVER_LESS_EQUAL, SOLVER_GREATER_EQUAL, SOLVER_EQUAL};
    double rhs[nRows]{10, 20, 5, 10};
    SAFE_SOLVER(s.addConstraints(nRows, 0, nullptr, nullptr, nullptr, senses, rhs, nullptr))
    std::vector<int> beg(nCols), ind;
    std::vector<double> val, obj(nCols, 1.0);
    for (int j = 0; j < nCols; ++j) {
        beg[j] = static_cast<int>(ind.size());
        // Row 0 contains all 60 columns; row 1 contains the first 10 columns (SoPlex probe).
        ind.push_back(0); val.push_back(1.0 + j);
        if (j < 10) { ind.push_back(1); val.push_back(100.0 + j); }
        if (j % 2 == 0) { ind.push_back(2); val.push_back(200.0 + j); }
        ind.push_back(3); val.push_back(300.0 + j);
    }
    SAFE_SOLVER(s.addVars(nCols, static_cast<int>(ind.size()), beg.data(), ind.data(), val.data(),
                          obj.data(), nullptr, nullptr, nullptr, nullptr))
    SAFE_SOLVER(s.updateModel())

    // Delete {1, 4, 6} plus scattered columns to trigger swap-delete reordering in backends like SoPlex.
    std::vector<int> delCols{1, 4, 6, 11, 17, 23, 29, 37, 41, 47};
    std::vector<int> origCol;
    for (int j = 0; j < nCols; ++j)
        if (std::find(delCols.begin(), delCols.end(), j) == delCols.end()) origCol.push_back(j);
    SAFE_SOLVER(s.delVars(static_cast<int>(delCols.size()), delCols.data()))
    // Also delete row 2 and modify a coefficient out of order to test getVars sorting.
    int delRow = 2;
    SAFE_SOLVER(s.delConstraints(1, &delRow))
    SAFE_SOLVER(s.updateModel())
    int modRow = 1, modCol = 40;
    double modVal = 777.0;
    SAFE_SOLVER(s.changeCoeffs(1, &modRow, &modCol, &modVal))
    SAFE_SOLVER(s.updateModel())

    const int remCols = static_cast<int>(origCol.size());
    std::vector<size_t> cbeg(3);
    std::vector<int> cind(remCols * 3);
    std::vector<double> cval(remCols * 3);
    size_t nz = 0;
    SAFE_SOLVER(s.XgetConstraints(&nz, cbeg.data(), cind.data(), cval.data(), 0, 3))
    // Row 0: all remCols columns in strictly ascending order with matching values.
    REQUIRE(cbeg[0] == 0 && cbeg[1] == static_cast<size_t>(remCols));
    for (int k = 0; k < remCols; ++k) {
        REQUIRE(cind[k] == k);
        near(cval[k], 1.0 + origCol[k]);
    }
    // Row 1: surviving columns from 0..9 ({0,2,3,5,7,8,9} -> new indices {0..6}) plus modCol=40.
    const size_t r1Start = cbeg[1], r1End = cbeg[2];
    REQUIRE(r1End - r1Start == 8);
    for (size_t k = r1Start + 1; k < r1End; ++k) REQUIRE(cind[k - 1] < cind[k]);
    for (int k = 0; k < 7; ++k) {
        REQUIRE(cind[r1Start + k] == k);
        near(cval[r1Start + k], 100.0 + origCol[k]);
    }
    REQUIRE(cind[r1Start + 7] == modCol);
    near(cval[r1Start + 7], modVal);

    // Check getVars on modCol (has rows 0, 1, 2 after row deletion + changeCoeffs).
    int vnz = 0, vbeg = 0, vind[3];
    double vval[3];
    SAFE_SOLVER(s.getVars(&vnz, &vbeg, vind, vval, modCol, 1))
    REQUIRE(vnz == 3 && vind[0] == 0 && vind[1] == 1 && vind[2] == 2);
    near(vval[0], 1.0 + origCol[modCol]);
    near(vval[1], modVal);
    near(vval[2], 300.0 + origCol[modCol]);
    SAFE_SOLVER(s.freeModel())
}

static void strongBranching(Solver &environment) {
    Solver s{};
    s.getEnv(&environment);
    SAFE_SOLVER(s.newModel("strong_branch", 0, nullptr, nullptr, nullptr, nullptr, nullptr))
    char senses[]{SOLVER_EQUAL, SOLVER_EQUAL, SOLVER_EQUAL, SOLVER_LESS_EQUAL};
    double rhs[]{1, 1, 1, 1};
    SAFE_SOLVER(s.addConstraints(4, 0, nullptr, nullptr, nullptr, senses, rhs, nullptr))
    // Artificial column 0, three singletons (1..3), three pairs (4..6), and one 3-customer route (7).
    int beg[]{0, 3, 5, 7, 8, 10, 12, 14};
    int ind[]{0, 1, 2,  0, 3,  1, 3,  2,  0, 1,  1, 2,  0, 2,  0, 1, 2};
    double val[]{1, 1, 1,  1, 1,  1, 1,  1,  1, 1,  1, 1,  1, 1,  1, 1, 1};
    double obj[]{1e8, 25, 25, 25, 10, 12, 14, 40};
    SAFE_SOLVER(s.addVars(8, 17, beg, ind, val, obj, nullptr, nullptr, nullptr, nullptr))
    SAFE_SOLVER(s.updateModel())

    // Cold uncrossed barrier followed by simplex must not leave a corrupted basis state.
    SAFE_SOLVER(s.setEnvCrossOver(SOLVER_CROSSOVER_DOWN))
    SAFE_SOLVER(s.reoptimize(SOLVER_BARRIER))
    optimal(s, 18);
    SAFE_SOLVER(s.setEnvCrossOver(SOLVER_CROSSOVER_DEFAULT))
    SAFE_SOLVER(s.reoptimize())
    optimal(s, 18);

    // Warm-basis strong-branching LP test (processLPTesting down/up branch flow).
    SAFE_SOLVER(s.setEnvCrossOver(SOLVER_CROSSOVER_DOWN))
    int branchRow = 4;
    int branchCols[]{4, 7};
    double branchOnes[]{1, 1}, pi[5], rc[8];
    SAFE_SOLVER(s.addConstraint(2, branchCols, branchOnes, SOLVER_EQUAL, 0, nullptr))
    SAFE_SOLVER(s.updateModel())
    SAFE_SOLVER(s.reoptimize(SOLVER_BARRIER))
    optimal(s, 37);
    SAFE_SOLVER(s.getDual(0, 5, pi))
    SAFE_SOLVER(s.getRC(0, 8, rc))

    double one = 1;
    int artiCol = 0;
    SAFE_SOLVER(s.setRhs(branchRow, 1, &one))
    SAFE_SOLVER(s.changeCoeffs(1, &branchRow, &artiCol, &one))
    SAFE_SOLVER(s.updateModel())
    SAFE_SOLVER(s.reoptimize(SOLVER_BARRIER))
    optimal(s, 35);
    SAFE_SOLVER(s.getDual(0, 5, pi))
    SAFE_SOLVER(s.getRC(0, 8, rc))

    SAFE_SOLVER(s.delConstraints(1, &branchRow))
    SAFE_SOLVER(s.updateModel())
    SAFE_SOLVER(s.setEnvCrossOver(SOLVER_CROSSOVER_DEFAULT))
    SAFE_SOLVER(s.reoptimize())
    optimal(s, 18);
    SAFE_SOLVER(s.freeModel())
}

static void bulkCoeffsAndHardening(Solver &environment) {
    // 1. Unsorted delConstraints / delVars and zero-length matrix extraction.
    {
        Solver s{};
        s.getEnv(&environment);
        double cost[]{10, 20, 30, 40, 50}, ub[]{10, 10, 10, 10, 10};
        SAFE_SOLVER(s.newModel("unsorted_del", 5, cost, nullptr, ub, nullptr, nullptr))
        int cbeg[]{0, 2, 3, 4}, cind[]{0, 1, 2, 3, 4};
        double cval[]{1, 1, 1, 1, 1}, rhs[]{2, 5, 1, 5};
        char senses[]{SOLVER_GREATER_EQUAL, SOLVER_GREATER_EQUAL, SOLVER_GREATER_EQUAL, SOLVER_GREATER_EQUAL};
        SAFE_SOLVER(s.addConstraints(4, 5, cbeg, cind, cval, senses, rhs, nullptr))
        SAFE_SOLVER(s.updateModel())
        SAFE_SOLVER(s.reoptimize())

        int nz0 = 99;
        size_t xnz0 = 99;
        SAFE_SOLVER(s.getConstraints(&nz0, nullptr, nullptr, nullptr, 0, 0))
        REQUIRE(nz0 == 0);
        SAFE_SOLVER(s.getVars(&nz0, nullptr, nullptr, nullptr, 0, 0))
        REQUIRE(nz0 == 0);
        SAFE_SOLVER(s.XgetConstraints(&xnz0, nullptr, nullptr, nullptr, 0, 0))
        REQUIRE(xnz0 == 0);
        SAFE_SOLVER(s.XgetVars(&xnz0, nullptr, nullptr, nullptr, 0, 0))
        REQUIRE(xnz0 == 0);

        int delRows[]{3, 1}, delCols[]{4, 2};
        SAFE_SOLVER(s.delConstraints(2, delRows))
        SAFE_SOLVER(s.delVars(2, delCols))
        SAFE_SOLVER(s.updateModel())
        int nr = 0, nc = 0;
        SAFE_SOLVER(s.getNumRow(&nr))
        SAFE_SOLVER(s.getNumCol(&nc))
        REQUIRE(nr == 2 && nc == 3);
        SAFE_SOLVER(s.reoptimize())
        optimal(s, 60);
        SAFE_SOLVER(s.freeModel())
    }

    // 2. Bulk changeCoeffs (>64 entries: inserts, overwrites, and zeroing out existing nonzeros)
    //    plus single-entry modifyCoefficient followed by LP export (checks OsiClp row cache).
    {
        Solver s{};
        s.getEnv(&environment);
        constexpr int ncols = 25;
        std::vector<double> cost(ncols), ub(ncols, 1.0);
        for (int j = 0; j < ncols; ++j) cost[j] = static_cast<double>(j + 1);
        SAFE_SOLVER(s.newModel("bulk_cc", ncols, cost.data(), nullptr, ub.data(), nullptr, nullptr))
        // Initially leave row 0 missing columns 2..ncols-1 so bulk changeCoeffs tests true insertions too.
        int cbeg[3]{0, 2, 2 + ncols};
        std::vector<int> cind;
        std::vector<double> cval;
        cind.push_back(0); cval.push_back(1.0);
        cind.push_back(1); cval.push_back(1.0);
        for (int r = 1; r < 3; ++r) {
            for (int j = 0; j < ncols; ++j) {
                cind.push_back(j);
                cval.push_back(1.0);
            }
        }
        char senses[3]{SOLVER_GREATER_EQUAL, SOLVER_GREATER_EQUAL, SOLVER_GREATER_EQUAL};
        double rhs[3]{2.0, 2.0, 2.0};
        SAFE_SOLVER(s.addConstraints(3, static_cast<int>(cind.size()), cbeg, cind.data(), cval.data(), senses, rhs, nullptr))
        SAFE_SOLVER(s.updateModel())
        SAFE_SOLVER(s.reoptimize())
        optimal(s, 3.0);

        std::vector<int> rows, cols;
        std::vector<double> vals;
        auto push = [&](int r, int c, double v) { rows.push_back(r); cols.push_back(c); vals.push_back(v); };
        push(0, 0, 0.0); push(1, 0, 0.0); push(2, 0, 0.0);
        push(0, 1, 0.0); push(1, 1, 2.0); push(2, 1, 2.0);
        push(0, 2, 2.0); // True insertion into row 0.
        for (int j = 3; j < ncols; ++j) {
            push(0, j, 1.0); // True insertions into row 0.
            push(1, j, 1.0); // Overwrites in row 1.
            push(2, j, 1.0); // Overwrites in row 2.
        }
        REQUIRE(rows.size() > 64);
        SAFE_SOLVER(s.changeCoeffs(static_cast<int>(rows.size()), rows.data(), cols.data(), vals.data()))
        SAFE_SOLVER(s.updateModel())
        double c00 = 1.0, c02 = 0.0, c11 = 0.0;
        SAFE_SOLVER(s.getCoeff(0, 0, c00))
        SAFE_SOLVER(s.getCoeff(0, 2, c02))
        SAFE_SOLVER(s.getCoeff(1, 1, c11))
        near(c00, 0.0);
        near(c02, 2.0);
        near(c11, 2.0);
        SAFE_SOLVER(s.reoptimize())
        optimal(s, 4.0);

        int rMod = 0, cMod = 2;
        double vMod = 1.0;
        SAFE_SOLVER(s.changeCoeffs(1, &rMod, &cMod, &vMod))
        SAFE_SOLVER(s.updateModel())
        SAFE_SOLVER(s.reoptimize())
        optimal(s, 7.0);

        const char *lpFile = "routeopt-bulk-test.lp";
        std::remove(lpFile);
        SAFE_SOLVER(s.write(lpFile))
        Solver reloaded{};
        reloaded.getEnv(&environment);
        SAFE_SOLVER(reloaded.readModel(lpFile))
        std::remove(lpFile);
        SAFE_SOLVER(reloaded.reoptimize())
        optimal(reloaded, 7.0);
        SAFE_SOLVER(reloaded.freeModel())
        SAFE_SOLVER(s.freeModel())
    }

    // 3. MIP row deletion + named LP export + re-solve after changing gap/time limit.
    {
        Solver s{};
        s.getEnv(&environment);
        double cost[]{2, 3}, ub[]{1, 1};
        char types[]{SOLVER_BINARY, SOLVER_BINARY};
        SAFE_SOLVER(s.newModel("mip_hardening", 2, cost, nullptr, ub, types, nullptr))
        int cbeg[]{0, 2}, cind[]{0, 1, 0};
        double cval[]{1, 1, 1}, rhs[]{1, 0};
        char senses[]{SOLVER_GREATER_EQUAL, SOLVER_LESS_EQUAL};
        char r0[] = "r_keep", r1[] = "r_drop";
        char *rnames[]{r0, r1};
        SAFE_SOLVER(s.addConstraints(2, 3, cbeg, cind, cval, senses, rhs, rnames))
        SAFE_SOLVER(s.updateModel())
        SAFE_SOLVER(s.mipOptimize())
        optimal(s, 3.0);

        int drop = 1;
        SAFE_SOLVER(s.delConstraints(1, &drop))
        SAFE_SOLVER(s.updateModel())
        const char *mipFile = "routeopt-mip-del.lp";
        std::remove(mipFile);
        SAFE_SOLVER(s.write(mipFile))
        std::remove(mipFile);
        SAFE_SOLVER(s.mipOptimize())
        optimal(s, 2.0);
        SAFE_SOLVER(s.setEnvMIPGap(1e-10, false))
        SAFE_SOLVER(s.setEnvTimeLimit(30))
        SAFE_SOLVER(s.mipOptimize())
        optimal(s, 2.0);
        SAFE_SOLVER(s.freeModel())
    }
}

int main() {
    Solver env{};
    SAFE_SOLVER(env.loadEnv(nullptr))
    SAFE_SOLVER(env.setEnvOutputFlag(0, true))
    SAFE_SOLVER(env.setEnvThreads(1, true))
    SAFE_SOLVER(env.setEnvInfUnbdInfo(1, true))
    SAFE_SOLVER(env.setEnvMIPGap(1e-9, true))
    SAFE_SOLVER(env.setEnvFeasibilityTol(1e-7, true))
    SAFE_SOLVER(env.setEnvIntFeasTol(1e-7, true))
    columnGeneration(env);
    master(env);
    maximization(env);
    binaryOnly(env);
    integerEdits(env);
    integerColumns(env);
    statuses(env);
    sortedMatrixAfterDeletes(env);
    strongBranching(env);
    bulkCoeffsAndHardening(env);
    env.freeEnv();
    std::cout << "PASS: LP, basis, edits, duals, MIP, cutoff, MPS and statuses\n";
}
