/*
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#include "native.hpp"
#include <climits>

namespace RouteOpt {
    void Solver::getEnv(const Solver *source) {
        env = source->env;
        defaults = source->defaults;
#if SOLVER_TYPE == 3
        logFile = source->logFile;
#elif SOLVER_TYPE == 1
        activeModel = source->activeModel;
#endif
    }

    void Solver::getSolver(const Solver *source) {
        getEnv(source);
        model = source->copyModel();
        if (!model) throw std::runtime_error("Cannot copy solver model");
        options = source->options;
        settingsChanged = true;
        status = 0;
        available = false;
    }

    int Solver::reoptimize(int method) const {
        status = 0;
        available = false;
        return solve(method);
    }

    int Solver::optimize() { return reoptimize(options.method); }
    int Solver::mipOptimize() { return optimize(); }
    int Solver::getStatus(int *v) const { *v = status; return 0; }
    int Solver::updateModel() { return 0; }

    int Solver::addConstraint(int nz, int *ind, double *val, char s, double rhs, const char *name) {
        int beg = 0;
        char *label = const_cast<char *>(name);
        return addConstraints(1, nz, &beg, ind, val, &s, &rhs, name ? &label : nullptr);
    }

    int Solver::addVar(int nz, int *ind, double *val, double obj, double lb, double ub, char type, const char *name) {
        int beg = 0;
        char *label = const_cast<char *>(name);
        return addVars(1, nz, &beg, ind, val, &obj, &lb, &ub, &type, name ? &label : nullptr);
    }

    int Solver::setRhs(int first, int n, double *rhs) {
        std::vector<char> senses(n);
        ROUTEOPT_CHECK(getSense(first, n, senses.data()));
        return setRhs(first, n, senses.data(), rhs);
    }

    int Solver::removeColLower(int i) { return setColLower(i, -SOLVER_INFINITY); }
    int Solver::removeColUpper(int i) { return setColUpper(i, SOLVER_INFINITY); }

    int Solver::setEnvThreads(int v, bool base) {
        if (v < 0) return -1;
        if (!base) settingsChanged = true;
        (base ? defaults : options).threads = v;
        return 0;
    }
    int Solver::setEnvOutputFlag(int v, bool base) { if (!base) settingsChanged = true; (base ? defaults : options).output = v; return 0; }
    int Solver::setEnvInfUnbdInfo(int v, bool base) { if (!base) settingsChanged = true; (base ? defaults : options).rays = v; return 0; }
    int Solver::setEnvMIPGap(double v, bool base) {
        if (!(v >= 0)) return -1;
        if (!base) settingsChanged = true;
        (base ? defaults : options).gap = v;
        return 0;
    }
    int Solver::setEnvFeasibilityTol(double v, bool base) {
        if (!(v > 0)) return -1;
        if (!base) settingsChanged = true;
        (base ? defaults : options).feasibility = v;
        return 0;
    }
    int Solver::setEnvIntFeasTol(double v, bool base) {
        if (!(v > 0)) return -1;
        if (!base) settingsChanged = true;
        (base ? defaults : options).integrality = v;
        return 0;
    }
    int Solver::setEnvTimeLimit(double v) {
        if (!(v >= 0)) return -1;
        settingsChanged = true;
        options.seconds = v;
        return 0;
    }
    int Solver::setEnvCutoff(double v) { settingsChanged = true; options.cutoff = v; return 0; }
    int Solver::setEnvMethod(int v) const { options.method = v; return 0; }
    int Solver::setEnvCrossOver(int v) const { settingsChanged = true; options.crossover = v; return 0; }
    int Solver::getEnvMethod(int *v) const { *v = options.method; return 0; }
    int Solver::getCrossOver(int *v) const { *v = options.crossover; return 0; }
    int Solver::getThreads(int *v) const { *v = options.threads; return 0; }

#if SOLVER_TYPE != 1
    int Solver::getSolCount(int *n) const { *n = available; return 0; }
    int Solver::getObjFromPool(int i, double *v) const { return i == 0 ? getObjVal(v) : -1; }
    int Solver::getSolFromPool(int i, int first, int n, double *v) const {
        return i == 0 ? getX(first, n, v) : -1;
    }

    namespace {
        int narrow(int n, size_t nz, const size_t *beg, std::vector<int> &out) {
            if (n < 0 || nz > INT_MAX || (nz && !beg)) return -1;
            if (!nz) return 0;
            out.reserve(n);
            for (int i = 0; i < n; ++i) {
                if (beg[i] > nz || (i ? beg[i] < beg[i-1] : beg[i] != 0)) return -1;
                out.push_back(static_cast<int>(beg[i]));
            }
            return 0;
        }
    }

    int Solver::XaddConstraints(int n, size_t nz, size_t *beg, int *ind, double *val,
                                char *s, double *rhs, char **names) {
        std::vector<int> starts;
        ROUTEOPT_CHECK(narrow(n, nz, beg, starts));
        return addConstraints(n, static_cast<int>(nz), starts.data(), ind, val, s, rhs, names);
    }

    int Solver::XaddVars(int n, size_t nz, size_t *beg, int *ind, double *val, double *obj,
                         double *lb, double *ub, char *types, char **names) {
        std::vector<int> starts;
        ROUTEOPT_CHECK(narrow(n, nz, beg, starts));
        return addVars(n, static_cast<int>(nz), starts.data(), ind, val, obj, lb, ub, types, names);
    }

    int Solver::XchangeCoeffs(size_t n, int *rows, int *cols, double *v) {
        return n > INT_MAX ? -1 : changeCoeffs(static_cast<int>(n), rows, cols, v);
    }

    int Solver::XgetConstraints(size_t *nz, size_t *beg, int *ind, double *v, int first, int n) const {
        std::vector<int> starts(beg ? n : 0);
        int count = 0;
        ROUTEOPT_CHECK(getConstraints(&count, starts.data(), ind, v, first, n));
        *nz = count;
        if (beg) std::copy(starts.begin(), starts.end(), beg);
        return 0;
    }

    int Solver::XgetVars(size_t *nz, size_t *beg, int *ind, double *v, int first, int n) const {
        std::vector<int> starts(beg ? n : 0);
        int count = 0;
        ROUTEOPT_CHECK(getVars(&count, starts.data(), ind, v, first, n));
        *nz = count;
        if (beg) std::copy(starts.begin(), starts.end(), beg);
        return 0;
    }
#endif
}
