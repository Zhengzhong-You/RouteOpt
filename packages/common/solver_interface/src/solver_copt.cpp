/*
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#include "native.hpp"
#include <filesystem>

namespace RouteOpt {
    int Solver::loadEnv(const char *log) {
        if (log) logFile = log;
        return COPT_CreateEnv(&env);
    }

    void Solver::freeEnv() { COPT_DeleteEnv(&env); }
    int Solver::freeModel() { return model ? COPT_DeleteProb(&model) : 0; }

    SOLVERmodel *Solver::copyModel() const {
        copt_prob *copy = nullptr;
        int error = COPT_CreateCopy(model, &copy);
        if (error) throw std::runtime_error("COPT_CreateCopy failed: " + std::to_string(error));
        return copy;
    }

    int Solver::newModel(const char *, int n, double *obj, double *lb, double *ub, char *kind, char **names) {
        options = defaults;
        settingsChanged = true;
        available = false;
        ROUTEOPT_CHECK(COPT_CreateProb(env, &model));
        if (!logFile.empty()) ROUTEOPT_CHECK(COPT_SetLogFile(model, logFile.c_str()));
        ROUTEOPT_CHECK(COPT_SetIntParam(model, COPT_INTPARAM_LOGGING, options.output));
        return addVars(n, 0, nullptr, nullptr, nullptr, obj, lb, ub, kind, names);
    }

    int Solver::readModel(const char *file) {
        ROUTEOPT_CHECK(newModel("read", 0, nullptr, nullptr, nullptr, nullptr, nullptr));
        const auto ext = std::filesystem::path(file).extension();
        if (ext == ".lp" || ext == ".LP") return COPT_ReadLp(model, file);
        return COPT_ReadMps(model, file);
    }
    int Solver::write(const char *file) const {
        const auto ext = std::filesystem::path(file).extension();
        if (ext == ".lp" || ext == ".LP") return COPT_WriteLp(model, file);
        return COPT_WriteMps(model, file);
    }

    int Solver::solve(int method) const {
        auto *p = model;
        int mip;
        ROUTEOPT_CHECK(COPT_GetIntAttr(p, COPT_INTATTR_ISMIP, &mip));
        if (settingsChanged || lastMethod != (mip ? MIP_METHOD : method)) {
            ROUTEOPT_CHECK(COPT_SetIntParam(p, COPT_INTPARAM_LOGGING, options.output));
            ROUTEOPT_CHECK(COPT_SetIntParam(p, COPT_INTPARAM_THREADS, options.threads));
            ROUTEOPT_CHECK(COPT_SetIntParam(p, COPT_INTPARAM_REQFARKASRAY, options.rays));
            ROUTEOPT_CHECK(COPT_SetDblParam(p, COPT_DBLPARAM_RELGAP, options.gap));
            ROUTEOPT_CHECK(COPT_SetDblParam(p, COPT_DBLPARAM_FEASTOL, options.feasibility));
            ROUTEOPT_CHECK(COPT_SetDblParam(p, COPT_DBLPARAM_INTTOL, options.integrality));
            ROUTEOPT_CHECK(COPT_SetDblParam(p, COPT_DBLPARAM_TIMELIMIT, std::min(options.seconds, COPT_INFINITY)));
            if (!mip) {
                // COPT has no separate selector for primal simplex.
                ROUTEOPT_CHECK(COPT_SetIntParam(p, COPT_INTPARAM_LPMETHOD, method == SOLVER_BARRIER ? 2 : 1));
                ROUTEOPT_CHECK(COPT_SetIntParam(p, COPT_INTPARAM_CROSSOVER, options.crossover == 0 ? 0 : 1));
            }
            settingsChanged = false;
            lastMethod = mip ? MIP_METHOD : method;
        }
        int error = COPT_Solve(p);
        if (error == COPT_RETCODE_LICENSE)
            std::cerr << "COPT license error. See https://copt.shanshu.ai/copt\n";
        if (error) return error;
        int code, has;
        ROUTEOPT_CHECK(COPT_GetIntAttr(p, mip ? COPT_INTATTR_MIPSTATUS : COPT_INTATTR_LPSTATUS, &code));
        switch (code) {
            case COPT_STATUS_OPTIMAL: status = SOLVER_OPTIMAL; break;
            case COPT_STATUS_INFEASIBLE: status = SOLVER_MIP_INFEASIBLE; break;
            case COPT_STATUS_UNBOUNDED: status = SOLVER_UNBOUNDED; break;
            case COPT_STATUS_INF_OR_UNB: {
                int nc = 0;
                ROUTEOPT_CHECK(COPT_GetIntAttr(p, COPT_INTATTR_COLS, &nc));
                std::vector<double> lo(nc), hi(nc);
                std::vector<char> types(mip ? nc : 0);
                if (nc) {
                    ROUTEOPT_CHECK(COPT_GetColInfo(p, COPT_DBLINFO_LB, nc, nullptr, lo.data()));
                    ROUTEOPT_CHECK(COPT_GetColInfo(p, COPT_DBLINFO_UB, nc, nullptr, hi.data()));
                    if (mip) ROUTEOPT_CHECK(COPT_GetColType(p, nc, nullptr, types.data()));
                }
                status = allFiniteBounds(nc, lo.data(), hi.data(), COPT_INFINITY, mip ? types.data() : nullptr)
                         ? SOLVER_MIP_INFEASIBLE : SOLVER_INF_OR_UNBD;
                break;
            }
            case COPT_STATUS_TIMEOUT: status = SOLVER_TIME_LIMIT; break;
            case COPT_STATUS_IMPRECISE:
            case COPT_STATUS_NUMERICAL: status = SOLVER_NUMERIC; break;
            default: status = SOLVER_INTERRUPTED;
        }
        ROUTEOPT_CHECK(COPT_GetIntAttr(p, mip ? COPT_INTATTR_HASMIPSOL : COPT_INTATTR_HASLPSOL, &has));
        available = has != 0;
        if (available && options.cutoff != SOLVER_INFINITY) {
            int sense;
            double obj;
            ROUTEOPT_CHECK(COPT_GetIntAttr(model, COPT_INTATTR_OBJSENSE, &sense));
            ROUTEOPT_CHECK(getObjVal(&obj));
            if ((obj - options.cutoff) * sense > 0) {
                available = false;
                if (status == SOLVER_OPTIMAL) status = SOLVER_CUTOFF;
            }
        }
        return 0;
    }

    int Solver::getNumRow(int *v) const { return COPT_GetIntAttr(model, COPT_INTATTR_ROWS, v); }
    int Solver::getNumCol(int *v) const { return COPT_GetIntAttr(model, COPT_INTATTR_COLS, v); }
    int Solver::addVars(int n, int nz, int *beg, int *ind, double *val, double *obj,
                        double *lb, double *ub, char *kind, char **names) {
        if (!n) return 0;
        auto starts = offsets(n, nz, beg);
        return COPT_AddCols(model, n, obj, starts.data(), nullptr, ind, val, kind, lb, ub, names);
    }
    int Solver::addConstraints(int n, int nz, int *beg, int *ind, double *val, char *s, double *rhs, char **names) {
        auto starts = offsets(n, nz, beg);
        std::vector<double> lo(n), hi(n);
        rowBounds(n, s, rhs, COPT_INFINITY, lo, hi);
        return COPT_AddRows(model, n, starts.data(), nullptr, ind, val, nullptr, lo.data(), hi.data(), names);
    }
    int Solver::setVTypeArray(int i, int n, char *types) {
        return COPT_SetColType(model, n, indices(i, n).data(), types);
    }
    int Solver::delConstraints(int n, int *ids) { return n ? COPT_DelRows(model, n, ids) : 0; }
    int Solver::delVars(int n, int *ids) { return n ? COPT_DelCols(model, n, ids) : 0; }
    int Solver::setModelSense(int v) { return COPT_SetObjSense(model, v); }
    int Solver::getCoeff(int i, int j, double &v) const { return COPT_GetElem(model, j, i, &v); }
    int Solver::changeCoeffs(int n, int *rows, int *cols, double *v) {
        return COPT_SetElems(model, n, cols, rows, v);
    }
    int Solver::changeObj(int i, int n, double *v) {
        return COPT_SetColObj(model, n, indices(i, n).data(), v);
    }
    int Solver::getObj(int i, int n, double *v) const {
        return COPT_GetColInfo(model, COPT_DBLINFO_OBJ, n, i ? indices(i,n).data() : nullptr, v);
    }
    int Solver::getObjVal(double *v) const {
        if (!available) return -1;
        int mip;
        ROUTEOPT_CHECK(COPT_GetIntAttr(model, COPT_INTATTR_ISMIP, &mip));
        return COPT_GetDblAttr(model, mip ? COPT_DBLATTR_BESTOBJ : COPT_DBLATTR_LPOBJVAL, v);
    }
    int Solver::getX(int i, int n, double *v) const {
        if (!available) return -1;
        return COPT_GetColInfo(model, COPT_DBLINFO_VALUE, n, i ? indices(i,n).data() : nullptr, v);
    }
    int Solver::getRC(int i, int n, double *v) const {
        return COPT_GetColInfo(model, COPT_DBLINFO_REDCOST, n, i ? indices(i,n).data() : nullptr, v);
    }
    int Solver::getDual(int i, int n, double *v) const {
        return COPT_GetRowInfo(model, COPT_DBLINFO_DUAL, n, i ? indices(i,n).data() : nullptr, v);
    }
    int Solver::getSlack(int i, int n, double *v) const {
        std::vector<double> activity(n);
        ROUTEOPT_CHECK(COPT_GetRowInfo(model, COPT_DBLINFO_SLACK, n, indices(i,n).data(), activity.data()));
        ROUTEOPT_CHECK(getRhs(i, n, v));
        for (int k = 0; k < n; ++k) v[k] -= activity[k];
        return 0;
    }
    int Solver::setColLower(int j, double v) {
        v = std::max(-COPT_INFINITY, v);
        return COPT_SetColLower(model, 1, &j, &v);
    }
    int Solver::setColUpper(int j, double v) {
        v = std::min(COPT_INFINITY, v);
        return COPT_SetColUpper(model, 1, &j, &v);
    }
    int Solver::getColLower(int j, double *v) const {
        ROUTEOPT_CHECK(COPT_GetColInfo(model, COPT_DBLINFO_LB, 1, &j, v));
        if (*v <= -COPT_INFINITY) *v = -SOLVER_INFINITY;
        return 0;
    }
    int Solver::getColUpper(int j, double *v) const {
        ROUTEOPT_CHECK(COPT_GetColInfo(model, COPT_DBLINFO_UB, 1, &j, v));
        if (*v >= COPT_INFINITY) *v = SOLVER_INFINITY;
        return 0;
    }

    namespace {
        int rows(copt_prob *p, int i, int n, char *s, double *rhs) {
            auto ids = indices(i, n);
            std::vector<double> lo(n), hi(n);
            ROUTEOPT_CHECK(COPT_GetRowInfo(p, COPT_DBLINFO_LB, n, ids.data(), lo.data()));
            ROUTEOPT_CHECK(COPT_GetRowInfo(p, COPT_DBLINFO_UB, n, ids.data(), hi.data()));
            return rowData(n, lo.data(), hi.data(), COPT_INFINITY, s, rhs);
        }

        int matrix(copt_prob *p, bool cols, int *nz, int *beg, int *ind, double *v, int i, int n) {
            if (n <= 0) { *nz = 0; return 0; }
            auto query = cols ? COPT_GetCols : COPT_GetRows;
            auto ids = indices(i,n);
            ROUTEOPT_CHECK(query(p, n, ids.data(), nullptr, nullptr, nullptr, nullptr, 0, nz));
            if (!beg) return 0;
            std::vector<int> starts(n+1);
            ROUTEOPT_CHECK(query(p, n, ids.data(), starts.data(), nullptr, ind, v, *nz, nz));
            sortSparseEntries(n, starts.data(), *nz, ind, v);
            std::copy_n(starts.begin(), n, beg);
            return 0;
        }
    }

    int Solver::getConstraints(int *nz, int *beg, int *ind, double *v, int i, int n) const {
        return matrix(model, false, nz, beg, ind, v, i, n);
    }
    int Solver::getVars(int *nz, int *beg, int *ind, double *v, int i, int n) const {
        return matrix(model, true, nz, beg, ind, v, i, n);
    }
    int Solver::getRhs(int i, int n, double *v) const { return rows(model, i, n, nullptr, v); }
    int Solver::getSense(int i, int n, char *s) { return rows(model, i, n, s, nullptr); }
    int Solver::setRhs(int i, int n, char *s, double *rhs) {
        auto ids = indices(i, n);
        std::vector<double> lo(n), hi(n);
        rowBounds(n, s, rhs, COPT_INFINITY, lo, hi);
        ROUTEOPT_CHECK(COPT_SetRowLower(model, n, ids.data(), lo.data()));
        return COPT_SetRowUpper(model, n, ids.data(), hi.data());
    }
    int Solver::getVBasis(int i, int n, int *v) const {
        std::vector<int> b(n);
        ROUTEOPT_CHECK(COPT_GetColBasis(model, n, indices(i,n).data(), b.data()));
        return readBasis(b, true, 0, n, v);
    }
    int Solver::getCBasis(int i, int n, int *v) const {
        std::vector<int> b(n);
        ROUTEOPT_CHECK(COPT_GetRowBasis(model, n, indices(i,n).data(), b.data()));
        return readBasis(b, false, 0, n, v);
    }
    int Solver::setVBasis(int i, int n, int *v) {
        int nc, nr;
        ROUTEOPT_CHECK(getNumCol(&nc));
        ROUTEOPT_CHECK(getNumRow(&nr));
        std::vector<int> cols(nc), rows(nr);
        ROUTEOPT_CHECK(COPT_GetBasis(model, cols.data(), rows.data()));
        ROUTEOPT_CHECK(writeBasis(cols, true, i, n, v));
        return COPT_SetBasis(model, cols.data(), rows.data());
    }
    int Solver::setCBasis(int i, int n, int *v) {
        int nc, nr;
        ROUTEOPT_CHECK(getNumCol(&nc));
        ROUTEOPT_CHECK(getNumRow(&nr));
        std::vector<int> cols(nc), rows(nr);
        ROUTEOPT_CHECK(COPT_GetBasis(model, cols.data(), rows.data()));
        ROUTEOPT_CHECK(writeBasis(rows, false, i, n, v));
        // A nonbasic <= row is at its upper bound in COPT.
        std::vector<double> lower(n);
        ROUTEOPT_CHECK(COPT_GetRowInfo(model, COPT_DBLINFO_LB, n, indices(i, n).data(), lower.data()));
        for (int k = 0; k < n; ++k)
            if (v[k] == -1 && lower[k] <= -COPT_INFINITY) rows[i+k] = COPT_BASIS_UPPER;
        return COPT_SetBasis(model, cols.data(), rows.data());
    }
}
