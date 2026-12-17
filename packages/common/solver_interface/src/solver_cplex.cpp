/* 
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#include "native.hpp"
#include <ilcplex/cplexx.h>
#include <cmath>
#include <limits>

namespace RouteOpt {
    namespace {
        std::vector<char> rowSenses(int n, const char *s) {
            std::vector<char> result(n);
            for (int k = 0; k < n; ++k)
                result[k] = s[k] == '=' ? 'E' : s[k] == '<' ? 'L' : 'G';
            return result;
        }

        bool isMip(CPXENVptr env, CPXLPptr p) {
            return CPXgetprobtype(env, p) != CPXPROB_LP;
        }

        int relaxIfContinuous(CPXENVptr env, CPXLPptr p) {
            if (isMip(env, p) && !CPXgetnumint(env, p) && !CPXgetnumbin(env, p))
                return CPXchgprobtype(env, p, CPXPROB_LP);
            return 0;
        }

        template<class T>
        int starts(int n, size_t nz, size_t *beg, std::vector<T> &out) {
            if (nz > std::numeric_limits<T>::max() || (nz && !beg)) return -1;
            if (nz) std::copy_n(beg, n, out.begin());
            return 0;
        }
    }

    int Solver::loadEnv(const char *log) {
        int error;
        activeModel = std::make_shared<SOLVERmodel *>(nullptr);
        env = CPXopenCPLEX(&error);
        return error || !log ? error : CPXsetlogfilename(env, log, "w");
    }

    void Solver::freeEnv() { CPXcloseCPLEX(&env); }
    int Solver::freeModel() { return model ? CPXfreeprob(env, &model) : 0; }

    SOLVERmodel *Solver::copyModel() const {
        int error;
        CPXLPptr copy = CPXcloneprob(env, model, &error);
        if (error) throw std::runtime_error("CPXcloneprob failed: " + std::to_string(error));
        return copy;
    }

    int Solver::newModel(const char *name, int n, double *obj, double *lb, double *ub, char *kind, char **names) {
        int error;
        options = defaults;
        settingsChanged = true;
        available = false;
        model = CPXcreateprob(env, &error, name);
        if (error || !n) return error;
        ROUTEOPT_CHECK(CPXnewcols(env, model, n, obj, lb, ub, nullptr, names));
        return kind ? setVTypeArray(0, n, kind) : 0;
    }

    int Solver::readModel(const char *file) {
        ROUTEOPT_CHECK(newModel("read", 0, nullptr, nullptr, nullptr, nullptr, nullptr));
        return CPXreadcopyprob(env, model, file, nullptr);
    }

    int Solver::solve(int method) const {
        auto p = model;
        bool mip = isMip(env, p);
        int error;
        if (settingsChanged || lastMethod != (mip ? MIP_METHOD : method) || *activeModel != model) {
            ROUTEOPT_CHECK(CPXsetintparam(env, CPX_PARAM_SCRIND, options.output));
            ROUTEOPT_CHECK(CPXsetintparam(env, CPX_PARAM_THREADS, options.threads));
            ROUTEOPT_CHECK(CPXsetdblparam(env, CPX_PARAM_TILIM, std::min(options.seconds, CPX_INFBOUND)));
            ROUTEOPT_CHECK(CPXsetdblparam(env, CPX_PARAM_EPGAP, options.gap));
            ROUTEOPT_CHECK(CPXsetdblparam(env, CPX_PARAM_EPINT, options.integrality));
            ROUTEOPT_CHECK(CPXsetdblparam(env, CPX_PARAM_EPRHS, options.feasibility));
            int algorithm = method == SOLVER_BARRIER ? CPX_ALG_BARRIER :
                            method == SOLVER_PRIMAL_SIMPLEX ? CPX_ALG_PRIMAL : CPX_ALG_DUAL;
            ROUTEOPT_CHECK(CPXsetintparam(env, CPX_PARAM_LPMETHOD, algorithm));
            ROUTEOPT_CHECK(CPXsetintparam(env, CPX_PARAM_SOLUTIONTYPE,
                !mip && method == SOLVER_BARRIER && options.crossover == 0 ? CPX_NONBASIC_SOLN : CPX_AUTO_SOLN));
            ROUTEOPT_CHECK(CPXsetdblparam(env, CPX_PARAM_CUTUP,
                mip && CPXgetobjsen(env, p) == CPX_MIN ? std::min(CPX_INFBOUND, options.cutoff) : CPX_INFBOUND));
            ROUTEOPT_CHECK(CPXsetdblparam(env, CPX_PARAM_CUTLO,
                mip && CPXgetobjsen(env, p) == CPX_MAX && options.cutoff != SOLVER_INFINITY ? options.cutoff : -CPX_INFBOUND));
            *activeModel = model;
            settingsChanged = false;
            lastMethod = mip ? MIP_METHOD : method;
        }
        error = mip ? CPXmipopt(env, p) : CPXlpopt(env, p);
        if (error == CPXERR_RESTRICTED_VERSION)
            std::cerr << "CPLEX Community Edition size limit exceeded (" << CPXgetnumrows(env, p) << " rows, "
                      << CPXgetnumcols(env, p) << " columns). See https://www.ibm.com/support/pages/node/138207\n";
        if (error) return error;
        const int code = CPXgetstat(env, p);
        switch (code) {
            case CPX_STAT_OPTIMAL:
            case CPXMIP_OPTIMAL:
            case CPXMIP_OPTIMAL_TOL: status = SOLVER_OPTIMAL; break;
            // The unscaled solution is available, but is not a proof for pruning.
            case CPX_STAT_OPTIMAL_INFEAS:
            case CPXMIP_OPTIMAL_INFEAS: status = SOLVER_SUBOPTIMAL; break;
            case CPX_STAT_INFEASIBLE:
            case CPXMIP_INFEASIBLE: status = SOLVER_MIP_INFEASIBLE; break;
            case CPX_STAT_UNBOUNDED:
            case CPXMIP_UNBOUNDED: status = SOLVER_UNBOUNDED; break;
            case CPX_STAT_INForUNBD:
            case CPXMIP_INForUNBD: {
                const int nc = CPXgetnumcols(env, p);
                std::vector<double> lo(nc), hi(nc);
                std::vector<char> types(mip ? nc : 0);
                if (nc) {
                    ROUTEOPT_CHECK(CPXgetlb(env, p, lo.data(), 0, nc - 1));
                    ROUTEOPT_CHECK(CPXgetub(env, p, hi.data(), 0, nc - 1));
                    if (mip) ROUTEOPT_CHECK(CPXgetctype(env, p, types.data(), 0, nc - 1));
                }
                status = allFiniteBounds(nc, lo.data(), hi.data(), CPX_INFBOUND, mip ? types.data() : nullptr)
                         ? SOLVER_MIP_INFEASIBLE : SOLVER_INF_OR_UNBD;
                break;
            }
            case CPX_STAT_ABORT_TIME_LIM:
            case CPXMIP_TIME_LIM_FEAS:
            case CPXMIP_TIME_LIM_INFEAS: status = SOLVER_TIME_LIMIT; break;
            case CPX_STAT_NUM_BEST: status = SOLVER_NUMERIC; break;
            default: status = SOLVER_INTERRUPTED;
        }
        available = status == SOLVER_OPTIMAL || status == SOLVER_SUBOPTIMAL || code == CPXMIP_TIME_LIM_FEAS;
        if (available && options.cutoff != SOLVER_INFINITY) {
            double obj;
            ROUTEOPT_CHECK(CPXgetobjval(env, p, &obj));
            if ((obj - options.cutoff) * CPXgetobjsen(env, p) > 0) {
                available = false;
                if (status == SOLVER_OPTIMAL) status = SOLVER_CUTOFF;
            }
        }
        return 0;
    }

    int Solver::getSlack(int first, int len, double *const values) const {
        return CPXgetslack(env, model, values, first, first + len - 1);
    }

    int Solver::getDual(int first, int len, double *const values) const {
        return CPXgetpi(env, model, values, first, first + len - 1);
    }

    int Solver::getNumRow(int *const valueP) const {
        *valueP = CPXgetnumrows(env, model);
        return 0;
    }

    int Solver::getNumCol(int *const valueP) const {
        *valueP = CPXgetnumcols(env, model);
        return 0;
    }

    int Solver::write(const char *filename) const {
        return CPXwriteprob(env, model, filename, nullptr);
    }

    int Solver::getObjVal(double *const valueP) const {
        return available ? CPXgetobjval(env, model, valueP) : -1;
    }

    int Solver::getObj(int first, int len, double *const values) const {
        return CPXgetobj(env, model, values, first, first + len - 1);
    }

    int Solver::getRhs(int first, int len, double *const values) const {
        return CPXgetrhs(env, model, values, first, first + len - 1);
    }

    int Solver::getX(int first, int len, double *const values) const {
        return CPXgetx(env, model, values, first, first + len - 1);
    }

    int Solver::getRC(int first, int len, double *const values) const {
        return CPXgetdj(env, model, values, first, first + len - 1);
    }

    int Solver::changeCoeffs(int cnt, int *const cind, int *const vind, double *const val) {
        return CPXchgcoeflist(env, model, cnt, cind, vind, val);
    }

    int Solver::getCoeff(int row, int col, double &value) const {
        return CPXgetcoef(env, model, row, col, &value);
    }

    namespace {
        int poolIndex(CPXENVptr env, CPXLPptr p, int sol) {
            const int count = CPXgetsolnpoolnumsolns(env, p);
            if (sol < 0 || sol >= count) return -2;
            if (sol == 0) return CPX_INCUMBENT_ID;
            const int nc = CPXgetnumcols(env, p);
            double incObj = 0;
            if (CPXgetobjval(env, p, &incObj)) return -2;
            std::vector<double> incX, candX;
            int incSlot = 0;
            for (int k = 0; k < count; ++k) {
                double obj = 0;
                if (CPXgetsolnpoolobjval(env, p, k, &obj) ||
                    std::abs(obj - incObj) > 1e-9 * (1.0 + std::abs(incObj)))
                    continue;
                if (!nc) { incSlot = k; break; }
                if (incX.empty()) {
                    incX.resize(nc);
                    candX.resize(nc);
                    if (CPXgetx(env, p, incX.data(), 0, nc - 1)) return -2;
                }
                if (CPXgetsolnpoolx(env, p, k, candX.data(), 0, nc - 1)) continue;
                bool same = true;
                for (int j = 0; j < nc; ++j) {
                    if (std::abs(incX[j] - candX[j]) > 1e-7) { same = false; break; }
                }
                if (same) { incSlot = k; break; }
            }
            return sol == incSlot ? 0 : sol;
        }
    }

    int Solver::getObjFromPool(int sol, double *valueP) const {
        if (!available) return -1;
        if (!isMip(env, model) || sol == 0) return sol == 0 ? getObjVal(valueP) : -1;
        const int slot = poolIndex(env, model, sol);
        return slot == -2 ? -1 : CPXgetsolnpoolobjval(env, model, slot, valueP);
    }

    int Solver::getSolFromPool(int i, int first, int len, double *values) const {
        if (!available) return -1;
        if (!isMip(env, model) || i == 0) return i == 0 ? getX(first, len, values) : -1;
        const int slot = poolIndex(env, model, i);
        return slot == -2 ? -1 : CPXgetsolnpoolx(env, model, slot, values, first, first + len - 1);
    }

    int Solver::getSolCount(int *v) const {
        *v = available && isMip(env, model) ? CPXgetsolnpoolnumsolns(env, model) : static_cast<int>(available);
        return 0;
    }

    int Solver::changeObj(int i, int n, double *v) {
        return CPXchgobj(env, model, n, indices(i, n).data(), v);
    }
    int Solver::setModelSense(int v) { settingsChanged = true; return CPXchgobjsen(env, model, v); }

    int Solver::setRhs(int first, int n, char *s, double *rhs) {
        auto ids = indices(first, n);
        ROUTEOPT_CHECK(CPXchgrhs(env, model, n, ids.data(), rhs));
        return CPXchgsense(env, model, n, ids.data(), rowSenses(n, s).data());
    }

    int Solver::getSense(int i, int n, char *s) {
        ROUTEOPT_CHECK(CPXgetsense(env, model, s, i, i+n-1));
        for (int j = 0; j < n; ++j) s[j] = s[j] == 'E' ? '=' : s[j] == 'L' ? '<' : '>';
        return 0;
    }

    int Solver::setVTypeArray(int i, int n, char *kind) {
        if (!n) return 0;
        if (!isMip(env, model) && std::all_of(kind, kind+n, [](char c) { return c == 'C'; })) return 0;
        ROUTEOPT_CHECK(CPXchgctype(env, model, n, indices(i, n).data(), kind));
        return relaxIfContinuous(env, model);
    }

    int Solver::addConstraints(int n, int nz, int *beg, int *ind, double *val, char *s, double *rhs, char **names) {
        std::vector<int> empty(beg ? 0 : n);
        return CPXaddrows(env, model, 0, n, nz, rhs, rowSenses(n, s).data(),
                          beg ? beg : empty.data(), ind, val, nullptr, names);
    }

    int Solver::addVars(int n, int nz, int *beg, int *ind, double *val, double *obj,
                        double *lb, double *ub, char *kind, char **names) {
        if (!nz) {
            int first = CPXgetnumcols(env, model);
            ROUTEOPT_CHECK(CPXnewcols(env, model, n, obj, lb, ub, nullptr, names));
            return kind ? setVTypeArray(first, n, kind) : 0;
        }
        ROUTEOPT_CHECK(CPXaddcols(env, model, n, nz, obj, beg, ind, val, lb, ub, names));
        return kind ? setVTypeArray(CPXgetnumcols(env, model)-n, n, kind) : 0;
    }

    int Solver::XaddVars(int n, size_t nz, size_t *beg, int *ind, double *val, double *obj,
                         double *lb, double *ub, char *kind, char **names) {
        std::vector<CPXNNZ> offsets(n);
        ROUTEOPT_CHECK(starts(n, nz, beg, offsets));
        ROUTEOPT_CHECK(CPXXaddcols(env, model, n, nz, obj, offsets.data(), ind, val, lb, ub, names));
        return kind ? setVTypeArray(CPXgetnumcols(env, model)-n, n, kind) : 0;
    }

    int Solver::XaddConstraints(int n, size_t nz, size_t *beg, int *ind, double *val, char *s, double *rhs, char **names) {
        std::vector<CPXNNZ> offsets(n);
        ROUTEOPT_CHECK(starts(n, nz, beg, offsets));
        return CPXXaddrows(env, model, 0, n, nz, rhs, rowSenses(n, s).data(), offsets.data(), ind, val, nullptr, names);
    }

    int Solver::XchangeCoeffs(size_t n, int *rows, int *cols, double *v) {
        if (n > std::numeric_limits<CPXNNZ>::max()) return -1;
        return CPXXchgcoeflist(env, model, n, rows, cols, v);
    }

    int Solver::delConstraints(int n, int *ids) {
        if (!n) return 0;
        std::vector<int> mask(CPXgetnumrows(env, model));
        for (int i = 0; i < n; ++i) mask.at(ids[i]) = 1;
        return CPXdelsetrows(env, model, mask.data());
    }

    int Solver::delVars(int n, int *ids) {
        if (!n) return 0;
        std::vector<int> mask(CPXgetnumcols(env, model));
        for (int i = 0; i < n; ++i) mask.at(ids[i]) = 1;
        ROUTEOPT_CHECK(CPXdelsetcols(env, model, mask.data()));
        return relaxIfContinuous(env, model);
    }

    namespace {
        template<class T, class I, class Query>
        int matrix(CPXENVptr e, CPXLPptr p, T *nz, T *beg, int *ind, double *val, int i, int n, Query query) {
            I count = 0, surplus = 0;
            // In RouteOpt nz is an output. Query the required space even when callers pass an uninitialized count.
            int error = query(e, p, &count, nullptr, nullptr, nullptr, 0, &surplus, i, i+n-1);
            if (error && error != CPXERR_NEGATIVE_SURPLUS) return error;
            *nz = error ? -surplus : count;
            if (!beg) return 0;
            std::vector<I> offsets(n);
            ROUTEOPT_CHECK(query(e, p, &count, offsets.data(), ind, val, *nz, &surplus, i, i+n-1));
            sortSparseEntries(n, offsets.data(), count, ind, val);
            std::copy(offsets.begin(), offsets.end(), beg);
            return 0;
        }
    }
    int Solver::getVars(int *nz, int *beg, int *ind, double *val, int i, int n) const {
        return matrix<int, int>(env, model, nz, beg, ind, val, i, n, CPXgetcols);
    }
    int Solver::getConstraints(int *nz, int *beg, int *ind, double *val, int i, int n) const {
        return matrix<int, int>(env, model, nz, beg, ind, val, i, n, CPXgetrows);
    }
    int Solver::XgetVars(size_t *nz, size_t *beg, int *ind, double *val, int i, int n) const {
        return matrix<size_t, CPXNNZ>(env, model, nz, beg, ind, val, i, n, CPXXgetcols);
    }
    int Solver::XgetConstraints(size_t *nz, size_t *beg, int *ind, double *val, int i, int n) const {
        return matrix<size_t, CPXNNZ>(env, model, nz, beg, ind, val, i, n, CPXXgetrows);
    }

    int Solver::setColLower(int j, double v) {
        v = std::max(-CPX_INFBOUND, v);
        return CPXchgbds(env, model, 1, &j, "L", &v);
    }
    int Solver::setColUpper(int j, double v) {
        v = std::min(CPX_INFBOUND, v);
        return CPXchgbds(env, model, 1, &j, "U", &v);
    }
    int Solver::getColLower(int j, double *v) const {
        ROUTEOPT_CHECK(CPXgetlb(env, model, v, j, j));
        if (*v <= -CPX_INFBOUND) *v = -SOLVER_INFINITY;
        return 0;
    }
    int Solver::getColUpper(int j, double *v) const {
        ROUTEOPT_CHECK(CPXgetub(env, model, v, j, j));
        if (*v >= CPX_INFBOUND) *v = SOLVER_INFINITY;
        return 0;
    }

    int Solver::getVBasis(int i, int n, int *v) const {
        std::vector<int> b(CPXgetnumcols(env, model));
        ROUTEOPT_CHECK(CPXgetbase(env, model, b.data(), nullptr));
        return readBasis(b, true, i, n, v);
    }
    int Solver::getCBasis(int i, int n, int *v) const {
        std::vector<int> b(CPXgetnumrows(env, model));
        ROUTEOPT_CHECK(CPXgetbase(env, model, nullptr, b.data()));
        return readBasis(b, false, i, n, v);
    }
    int Solver::setVBasis(int i, int n, int *v) {
        std::vector<int> cols(CPXgetnumcols(env, model)), rows(CPXgetnumrows(env, model), CPX_BASIC);
        int error = CPXgetbase(env, model, cols.data(), rows.data());
        if (error && error != CPXERR_NO_BASIC_SOLN) return error;
        ROUTEOPT_CHECK(writeBasis(cols, true, i, n, v));
        return CPXcopybase(env, model, cols.data(), rows.data());
    }
    int Solver::setCBasis(int i, int n, int *v) {
        std::vector<int> cols(CPXgetnumcols(env, model)), rows(CPXgetnumrows(env, model), CPX_BASIC);
        int error = CPXgetbase(env, model, cols.data(), rows.data());
        if (error && error != CPXERR_NO_BASIC_SOLN) return error;
        ROUTEOPT_CHECK(writeBasis(rows, false, i, n, v));
        return CPXcopybase(env, model, cols.data(), rows.data());
    }
}
