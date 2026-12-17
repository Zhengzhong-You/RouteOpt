/*
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#include "native.hpp"
#include <Mindopt.h>
#include <cstdlib>
#include <limits>

namespace RouteOpt {
    int Solver::loadEnv(const char *log) {
        // MindOpt loads the MILP engine separately at the first integer solve.
        if (!std::getenv("LIBMILP_PATH")) {
#ifdef _WIN32
            ROUTEOPT_CHECK(_putenv_s("LIBMILP_PATH", ROUTEOPT_MINDOPT_LIB_DIR));
#else
            ROUTEOPT_CHECK(setenv("LIBMILP_PATH", ROUTEOPT_MINDOPT_LIB_DIR, 0));
#endif
        }
        int error = MDOloadenv(&env, log);
        if (error) {
            if (env) MDOfreeenv(env);
            return error;
        }

        return 0;
    }

    void Solver::freeEnv() { MDOfreeenv(env); env = nullptr; }
    int Solver::freeModel() {
        if (!model) return 0;
        int error = MDOfreemodel(model);
        model = nullptr;
        return error;
    }

    SOLVERmodel *Solver::copyModel() const { return MDOcopymodel(model); }

    int Solver::newModel(const char *name, int n, double *obj, double *lb, double *ub,
                         char *kind, char **names) {
        options = defaults;
        settingsChanged = true;
        available = false;
        ROUTEOPT_CHECK(MDOnewmodel(env, &model, name, 0, nullptr, nullptr, nullptr, nullptr, nullptr));
        return addVars(n, 0, nullptr, nullptr, nullptr, obj, lb, ub, kind, names);
    }

    int Solver::readModel(const char *file) {
        options = defaults;
        settingsChanged = true;
        available = false;
        return MDOreadmodel(env, file, &model);
    }

    int Solver::write(const char *file) const { return MDOwrite(model, file); }
    int Solver::getNumRow(int *n) const { return MDOgetintattr(model, MDO_INT_ATTR_NUM_CONSTRS, n); }
    int Solver::getNumCol(int *n) const { return MDOgetintattr(model, MDO_INT_ATTR_NUM_VARS, n); }

    int Solver::solve(int method) const {
        auto *p = model;
        auto *env = MDOgetenv(p);
        int integerCount;
        ROUTEOPT_CHECK(MDOgetintattr(p, MDO_INT_ATTR_NUM_INT_VARS, &integerCount));
        const bool mip = integerCount != 0;
        if (settingsChanged || lastMethod != (mip ? MIP_METHOD : method)) {
            ROUTEOPT_CHECK(MDOsetintparam(env, MDO_INT_PAR_OUTPUT_FLAG, options.output));
            ROUTEOPT_CHECK(MDOsetintparam(env, MDO_INT_PAR_NUM_THREADS, options.threads));
            ROUTEOPT_CHECK(MDOsetdblparam(env, MDO_DBL_PAR_MIP_GAP_REL, options.gap));
            ROUTEOPT_CHECK(MDOsetdblparam(env, MDO_DBL_PAR_MIP_INTEGER_TOLERANCE, options.integrality));
            ROUTEOPT_CHECK(MDOsetdblparam(env, MDO_DBL_PAR_SPX_PRIMAL_TOLERANCE, options.feasibility));
            ROUTEOPT_CHECK(MDOsetdblparam(env, MDO_DBL_PAR_IPM_PRIMAL_TOLERANCE, options.feasibility));
            ROUTEOPT_CHECK(MDOsetdblparam(env, MDO_DBL_PAR_MAX_TIME, options.seconds));
            if (mip) {
                ROUTEOPT_CHECK(MDOsetdblparam(env, MDO_DBL_PAR_MIP_CUTOFF,
                    options.cutoff == SOLVER_INFINITY ? std::numeric_limits<double>::max() : options.cutoff));
            } else {
                ROUTEOPT_CHECK(MDOsetintparam(env, MDO_INT_PAR_METHOD, method));
                ROUTEOPT_CHECK(MDOsetintparam(env, MDO_INT_PAR_SOLUTION_TARGET, options.crossover == 0));
            }
            settingsChanged = false;
            lastMethod = mip ? MIP_METHOD : method;
        }
        ROUTEOPT_CHECK(MDOoptimize(p));
        int code;
        ROUTEOPT_CHECK(MDOgetintattr(p, MDO_INT_ATTR_STATUS, &code));
        // Verify nonoptimal barrier results on ill-conditioned branch LPs with a fresh basis.
        if (!mip && method == SOLVER_BARRIER && code != MDO_OPTIMAL &&
            code != MDO_TIME_LIMIT && code != MDO_INTERRUPTED) {
            settingsChanged = true;  // Restore the requested method and target on the next solve.
            ROUTEOPT_CHECK(MDOreset(p, 0));
            ROUTEOPT_CHECK(MDOsetintparam(env, MDO_INT_PAR_METHOD, SOLVER_DUAL_SIMPLEX));
            ROUTEOPT_CHECK(MDOsetintparam(env, MDO_INT_PAR_SOLUTION_TARGET, 0));
            ROUTEOPT_CHECK(MDOoptimize(p));
            ROUTEOPT_CHECK(MDOgetintattr(p, MDO_INT_ATTR_STATUS, &code));
        }
        switch (code) {
            case MDO_OPTIMAL: status = SOLVER_OPTIMAL; break;
            case MDO_INFEASIBLE: status = SOLVER_MIP_INFEASIBLE; break;
            case MDO_UNBOUNDED: status = SOLVER_UNBOUNDED; break;
            case MDO_INF_OR_UBD: {
                int nc = 0;
                ROUTEOPT_CHECK(MDOgetintattr(p, MDO_INT_ATTR_NUM_VARS, &nc));
                std::vector<double> lo(nc), hi(nc);
                std::vector<char> types(mip ? nc : 0);
                if (nc) {
                    ROUTEOPT_CHECK(MDOgetdblattrarray(p, MDO_DBL_ATTR_LB, 0, nc, lo.data()));
                    ROUTEOPT_CHECK(MDOgetdblattrarray(p, MDO_DBL_ATTR_UB, 0, nc, hi.data()));
                    if (mip) ROUTEOPT_CHECK(MDOgetcharattrarray(p, MDO_CHAR_ATTR_VTYPE, 0, nc, types.data()));
                }
                status = allFiniteBounds(nc, lo.data(), hi.data(), MDO_INFINITY, mip ? types.data() : nullptr)
                         ? SOLVER_MIP_INFEASIBLE : SOLVER_INF_OR_UNBD;
                break;
            }
            case MDO_TIME_LIMIT: status = SOLVER_TIME_LIMIT; break;
            case MDO_SUB_OPTIMAL: status = SOLVER_SUBOPTIMAL; break;
            default: status = SOLVER_INTERRUPTED;
        }
        int has;
        ROUTEOPT_CHECK(MDOgetintattr(p, MDO_INT_ATTR_HAS_SOLUTION, &has));
        available = has != 0;
        return 0;
    }

    int Solver::addVars(int n, int nz, int *beg, int *ind, double *val, double *obj,
                        double *lb, double *ub, char *kind, char **names) {
        if (!n) return 0;
        int first;
        if (kind) ROUTEOPT_CHECK(getNumCol(&first));
        auto starts = offsets(n, nz, beg);
        auto hi = bounds(n, ub, MDO_INFINITY, MDO_INFINITY);
        if (!ub && kind) for (int i = 0; i < n; ++i) if (kind[i] == SOLVER_BINARY) hi[i] = 1;
        ROUTEOPT_CHECK(MDOaddvars(model, n, nz, starts.data(), ind, val, obj,
            bounds(n, lb, 0, MDO_INFINITY).data(), hi.data(), nullptr, const_cast<const char **>(names)));
        return kind ? setVTypeArray(first, n, kind) : 0;
    }

    int Solver::setVTypeArray(int first, int n, char *kind) {
        // Set VType explicitly. MindOpt 2.3 can treat an all-binary input matrix as continuous.
        return MDOsetcharattrarray(model, MDO_CHAR_ATTR_VTYPE, first, n, kind);
    }

    int Solver::addConstraints(int n, int nz, int *beg, int *ind, double *val,
                               char *s, double *rhs, char **names) {
        auto starts = offsets(n, nz, beg);
        return MDOaddconstrs(model, n, nz, starts.data(), ind, val, s, rhs, const_cast<const char **>(names));
    }

    int Solver::delConstraints(int n, int *ids) { return n ? MDOdelconstrs(model, n, ids) : 0; }
    int Solver::delVars(int n, int *ids) { return n ? MDOdelvars(model, n, ids) : 0; }
    int Solver::getConstraints(int *nz, int *beg, int *ind, double *val, int i, int n) const {
        if (n <= 0) { *nz = 0; return 0; }
        ROUTEOPT_CHECK(MDOgetconstrs(model, nz, beg, ind, val, i, n));
        sortSparseEntries(n, beg, *nz, ind, val);
        return 0;
    }
    int Solver::getVars(int *nz, int *beg, int *ind, double *val, int i, int n) const {
        if (n <= 0) { *nz = 0; return 0; }
        ROUTEOPT_CHECK(MDOgetvars(model, nz, beg, ind, val, i, n));
        sortSparseEntries(n, beg, *nz, ind, val);
        return 0;
    }
    int Solver::changeCoeffs(int n, int *rows, int *cols, double *val) {
        return MDOchgcoeffs(model, n, rows, cols, val);
    }
    int Solver::getCoeff(int i, int j, double &v) const { return MDOgetcoeff(model, i, j, &v); }
    int Solver::changeObj(int first, int n, double *v) {
        return MDOsetdblattrarray(model, MDO_DBL_ATTR_OBJ, first, n, v);
    }
    int Solver::getObj(int first, int n, double *v) const {
        return MDOgetdblattrarray(model, MDO_DBL_ATTR_OBJ, first, n, v);
    }
    int Solver::setModelSense(int v) { return MDOsetintattr(model, MDO_INT_ATTR_MODEL_SENSE, v); }
    int Solver::setColLower(int j, double v) {
        return MDOsetdblattrelement(model, MDO_DBL_ATTR_LB, j, std::max(-MDO_INFINITY, v));
    }
    int Solver::setColUpper(int j, double v) {
        return MDOsetdblattrelement(model, MDO_DBL_ATTR_UB, j, std::min(MDO_INFINITY, v));
    }
    int Solver::getColLower(int j, double *v) const {
        ROUTEOPT_CHECK(MDOgetdblattrelement(model, MDO_DBL_ATTR_LB, j, v));
        if (*v <= -MDO_INFINITY) *v = -SOLVER_INFINITY;
        return 0;
    }
    int Solver::getColUpper(int j, double *v) const {
        ROUTEOPT_CHECK(MDOgetdblattrelement(model, MDO_DBL_ATTR_UB, j, v));
        if (*v >= MDO_INFINITY) *v = SOLVER_INFINITY;
        return 0;
    }

    namespace {
        int rows(MDOmodel *p, int i, int n, char *sense, double *rhs) {
            std::vector<double> lo(n), hi(n);
            ROUTEOPT_CHECK(MDOgetdblattrarray(p, MDO_DBL_ATTR_LHS, i, n, lo.data()));
            ROUTEOPT_CHECK(MDOgetdblattrarray(p, MDO_DBL_ATTR_RHS, i, n, hi.data()));
            return rowData(n, lo.data(), hi.data(), MDO_INFINITY, sense, rhs);
        }
        int getBasis(MDOmodel *p, bool cols, int i, int n, int *v) {
            ROUTEOPT_CHECK(MDOgetintattrarray(p, cols ? MDO_INT_ATTR_COL_BASIS : MDO_INT_ATTR_ROW_BASIS, i, n, v));
            for (int k = 0; k < n; ++k)
                v[k] = v[k] == 1 ? 0 : !cols || v[k] == 3 || v[k] == 5 ? -1 : v[k] == 2 ? -2 : -3;
            return 0;
        }
    }

    int Solver::getRhs(int i, int n, double *v) const { return rows(model, i, n, nullptr, v); }
    int Solver::getSense(int i, int n, char *s) { return rows(model, i, n, s, nullptr); }
    int Solver::setRhs(int i, int n, char *s, double *rhs) {
        std::vector<double> lo(n), hi(n);
        rowBounds(n, s, rhs, MDO_INFINITY, lo, hi);
        ROUTEOPT_CHECK(MDOsetdblattrarray(model, MDO_DBL_ATTR_LHS, i, n, lo.data()));
        return MDOsetdblattrarray(model, MDO_DBL_ATTR_RHS, i, n, hi.data());
    }

    int Solver::getObjVal(double *v) const { return available ? MDOgetdblattr(model, MDO_DBL_ATTR_OBJ_VAL, v) : -1; }
    int Solver::getX(int i, int n, double *v) const {
        return available ? MDOgetdblattrarray(model, MDO_DBL_ATTR_PRIMAL_SOLN, i, n, v) : -1;
    }
    int Solver::getDual(int i, int n, double *v) const {
        return MDOgetdblattrarray(model, MDO_DBL_ATTR_DUAL_SOLN, i, n, v);
    }
    int Solver::getRC(int i, int n, double *v) const {
        return MDOgetdblattrarray(model, MDO_DBL_ATTR_REDUCED_COST, i, n, v);
    }
    int Solver::getSlack(int i, int n, double *v) const {
        std::vector<double> activity(n);
        int integers;
        ROUTEOPT_CHECK(MDOgetintattr(model, MDO_INT_ATTR_NUM_INT_VARS, &integers));
        if (!integers) {
            ROUTEOPT_CHECK(MDOgetdblattrarray(model, MDO_DBL_ATTR_ACTIVITY, i, n, activity.data()));
        } else {
            // Activity may be unset for an integer incumbent.
            int nz, cols;
            ROUTEOPT_CHECK(getNumCol(&cols));
            ROUTEOPT_CHECK(getConstraints(&nz, nullptr, nullptr, nullptr, i, n));
            std::vector<int> begin(n+1), index(nz);
            std::vector<double> x(cols), coeff(nz);
            ROUTEOPT_CHECK(getX(0, cols, x.data()));
            ROUTEOPT_CHECK(getConstraints(&nz, begin.data(), index.data(), coeff.data(), i, n));
            begin[n] = nz;
            for (int k = 0; k < n; ++k)
                for (int a = begin[k]; a < begin[k+1]; ++a) activity[k] += coeff[a] * x[index[a]];
        }
        ROUTEOPT_CHECK(getRhs(i, n, v));
        for (int k = 0; k < n; ++k) v[k] -= activity[k];
        return 0;
    }
    int Solver::getVBasis(int i, int n, int *v) const { return getBasis(model, true, i, n, v); }
    int Solver::getCBasis(int i, int n, int *v) const { return getBasis(model, false, i, n, v); }
    int Solver::setVBasis(int i, int n, int *v) {
        std::vector<int> basis(n);
        for (int k = 0; k < n; ++k) basis[k] = v[k] == 0 ? 1 : v[k] == -1 ? 3 : v[k] == -2 ? 2 : 0;
        return MDOsetintattrarray(model, MDO_INT_ATTR_COL_BASIS, i, n, basis.data());
    }
    int Solver::setCBasis(int i, int n, int *v) {
        std::vector<int> basis(n);
        std::vector<char> s(n);
        ROUTEOPT_CHECK(getSense(i, n, s.data()));
        for (int k = 0; k < n; ++k) basis[k] = v[k] == 0 ? 1 : s[k] == '<' ? 2 : s[k] == '=' ? 5 : 3;
        return MDOsetintattrarray(model, MDO_INT_ATTR_ROW_BASIS, i, n, basis.data());
    }
}
