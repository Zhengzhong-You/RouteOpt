/*
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#include "native.hpp"
#include <lpi/lpi.h>
#include <scip/scip.h>
#include <scip/scipdefplugins.h>
#include <iostream>
#include <memory>
#include <mutex>
#include <unordered_map>

namespace RouteOpt {
    namespace {
        int checked(SCIP_RETCODE code) {
            if (code == SCIP_OKAY) return 0;
            SCIPprintError(code);
            return code == SCIP_ERROR ? -1 : static_cast<int>(code);
        }

        SCIP_OBJSEN lpSense(int sense) {
            return sense == SOLVER_MIN_SENSE ? SCIP_OBJSEN_MINIMIZE : SCIP_OBJSEN_MAXIMIZE;
        }

        template<class T>
        void compact(std::vector<T> &values, const std::vector<int> &mapping) {
            size_t n = 0;
            for (size_t i = 0; i < values.size(); ++i)
                if (mapping[i] >= 0) values[n++] = values[i];
            values.resize(n);
        }

        void warnNoBarrierOnce() {
            static std::once_flag once;
            std::call_once(once, []() {
                std::cerr
                    << "[RouteOpt][SCIP] Notice: the linked SCIP LPI backend (e.g., SoPlex) does not "
                    << "provide a barrier solver; SOLVER_BARRIER requests are routed to warm-started dual simplex.\n";
            });
        }
    }

    struct SOLVERenv { std::string log; };

    // LP nodes own only the LPI. Transfer the live matrix once, on first use of SCIP.
    struct SOLVERmodel {
        SCIP_LPI *lp{};
        SCIP *ip{};
        std::string name;
        double offset = 0;
        std::vector<char> kinds;
        // Snapshot of the LPI basis taken before appending temporary rows (e.g.,
        // strong-branching probes). Deleting or modifying a nonbasic appended row
        // causes SoPlex to lose or degrade the basis; restoring the parent basis
        // cuts strong-branching simplex iterations roughly in half.
        std::vector<int> savedCStat, savedRStat;
        int savedRows = -1, savedCols = -1;
        bool restoreAppendedBasis = false;
        void clearSavedBasis() {
            savedCStat.clear();
            savedRStat.clear();
            savedRows = savedCols = -1;
            restoreAppendedBasis = false;
        }
        int integers = 0;
        std::vector<double> zeros, infinity;
        std::vector<std::string> colNames, rowNames;
        std::vector<SCIP_VAR *> vars;
        std::vector<SCIP_CONS *> rows;
        int varId = 0, rowId = 0;

        ~SOLVERmodel() {
            if (lp) SCIPlpiFree(&lp);
            if (ip) SCIPfree(&ip);
        }

        bool mip() const { return integers != 0; }

        int edit() {
            return !ip || SCIPgetStage(ip) == SCIP_STAGE_PROBLEM ? 0 : checked(SCIPfreeTransform(ip));
        }

        int openIP(const std::string &log) {
            ROUTEOPT_CHECK(checked(SCIPcreate(&ip)));
            ROUTEOPT_CHECK(checked(SCIPincludeDefaultPlugins(ip)));
            if (!log.empty()) SCIPsetMessagehdlrLogfile(ip, log.c_str());
            return checked(SCIPcreateProbBasic(ip, name.c_str()));
        }

        int appendVar(char kind, double obj, double lo, double hi, const char *label) {
            auto type = kind == 'C' ? SCIP_VARTYPE_CONTINUOUS : kind == 'B' ? SCIP_VARTYPE_BINARY : SCIP_VARTYPE_INTEGER;
            SCIP_VAR *v = nullptr;
            const auto id = varId++;
            const auto varName = label ? label : "x"+std::to_string(id);
            ROUTEOPT_CHECK(checked(SCIPcreateVarBasic(ip, &v, varName.c_str(),
                std::max(kind == 'B' ? 0. : -SCIPinfinity(ip), lo),
                std::min(kind == 'B' ? 1. : SCIPinfinity(ip), hi), obj, type)));
            ROUTEOPT_CHECK(checked(SCIPaddVar(ip, v)));
            vars.push_back(v);
            return checked(SCIPreleaseVar(ip, &v));
        }

        int appendRows(int n, int nz, const int *beg, const int *ind, double *val,
                       const double *lo, const double *hi, char **names) {
            std::vector<SCIP_VAR *> entries;
            if (rows.empty()) rows.reserve(n);
            for (int i = 0; i < n; ++i) {
                const int start = nz ? beg[i] : 0;
                const int end = !nz || i+1 == n ? nz : beg[i+1];
                entries.clear();
                for (int k = start; k < end; ++k) entries.push_back(vars[ind[k]]);
                SCIP_CONS *c = nullptr;
                const auto id = rowId++;
                const int rowIdx = static_cast<int>(rows.size());
                const char *label = names ? names[i] : nullptr;
                if (!label && rowIdx < int(rowNames.size()) && !rowNames[rowIdx].empty())
                    label = rowNames[rowIdx].c_str();
                const auto rowName = label ? label : "r"+std::to_string(id);
                ROUTEOPT_CHECK(checked(SCIPcreateConsBasicLinear(ip, &c, rowName.c_str(), end-start, entries.data(),
                    nz ? val+start : nullptr, std::max(lo[i], -SCIPinfinity(ip)), std::min(hi[i], SCIPinfinity(ip)))));
                ROUTEOPT_CHECK(checked(SCIPaddCons(ip, c)));
                rows.push_back(c);
                ROUTEOPT_CHECK(checked(SCIPreleaseCons(ip, &c)));
            }
            return 0;
        }

        int ensureIP(const std::string &log) {
            if (ip) return 0;
            int nc, nr, nz;
            SCIP_OBJSEN sense;
            ROUTEOPT_CHECK(checked(SCIPlpiGetNCols(lp, &nc)));
            ROUTEOPT_CHECK(checked(SCIPlpiGetNRows(lp, &nr)));
            ROUTEOPT_CHECK(checked(SCIPlpiGetNNonz(lp, &nz)));
            ROUTEOPT_CHECK(checked(SCIPlpiGetObjsen(lp, &sense)));
            ROUTEOPT_CHECK(openIP(log));
            ROUTEOPT_CHECK(checked(SCIPsetObjsense(ip, sense == SCIP_OBJSEN_MINIMIZE ?
                                                    SCIP_OBJSENSE_MINIMIZE : SCIP_OBJSENSE_MAXIMIZE)));
            if (offset) ROUTEOPT_CHECK(checked(SCIPaddOrigObjoffset(ip, offset)));
            std::vector<double> lo(std::max(nc, nr)), hi(lo.size());
            if (nc) {
                std::vector<double> obj(nc);
                ROUTEOPT_CHECK(checked(SCIPlpiGetObj(lp, 0, nc-1, obj.data())));
                ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(lp, 0, nc-1, lo.data(), hi.data())));
                vars.reserve(nc);
                for (int j = 0; j < nc; ++j)
                    ROUTEOPT_CHECK(appendVar(kinds.empty() ? 'C' : kinds[j], obj[j], lo[j], hi[j],
                        !colNames.empty() && !colNames[j].empty() ? colNames[j].c_str() : nullptr));
            }
            if (nr) {
                std::vector<int> beg(nr), ind(nz+1);
                std::vector<double> val(nz+1);
                ROUTEOPT_CHECK(checked(SCIPlpiGetRows(lp, 0, nr-1, lo.data(), hi.data(), &nz,
                                                     beg.data(), ind.data(), val.data())));
                ROUTEOPT_CHECK(appendRows(nr, nz, beg.data(), ind.data(), val.data(), lo.data(), hi.data(), nullptr));
            }
            return 0;
        }

        int colBounds(int j, double lo, double hi) {
            if (SCIPvarGetType(vars[j]) == SCIP_VARTYPE_BINARY) {
                lo = std::max(0., lo);
                hi = std::min(1., hi);
            }
            ROUTEOPT_CHECK(checked(SCIPchgVarLb(ip, vars[j], std::max(lo, -SCIPinfinity(ip)))));
            return checked(SCIPchgVarUb(ip, vars[j], std::min(hi, SCIPinfinity(ip))));
        }
    };

    int Solver::loadEnv(const char *log) { env = new SOLVERenv{log ? log : ""}; return 0; }
    void Solver::freeEnv() { delete env; env = nullptr; }
    int Solver::freeModel() { delete model; model = nullptr; available = false; return 0; }

    int Solver::newModel(const char *name, int n, double *obj, double *lb, double *ub, char *kind, char **names) {
        options = defaults;
        settingsChanged = true;
        available = false;
        model = new SOLVERmodel;
        model->name = name ? name : "RouteOpt";
        ROUTEOPT_CHECK(checked(SCIPlpiCreate(&model->lp, nullptr, model->name.c_str(), SCIP_OBJSEN_MINIMIZE)));
        return addVars(n, 0, nullptr, nullptr, nullptr, obj, lb, ub, kind, names);
    }

    int Solver::getNumRow(int *n) const { return checked(SCIPlpiGetNRows(model->lp, n)); }
    int Solver::getNumCol(int *n) const { return checked(SCIPlpiGetNCols(model->lp, n)); }

    int Solver::addVars(int n, int nz, int *beg, int *ind, double *val, double *obj,
                        double *lb, double *ub, char *kind, char **names) {
        if (!n) return 0;
        available = false;
        const double inf = SCIPlpiInfinity(model->lp);
        if ((!lb || !obj) && int(model->zeros.size()) < n) model->zeros.resize(n, 0.);
        if (!ub && int(model->infinity.size()) < n) model->infinity.resize(n, inf);
        if (!obj) obj = model->zeros.data();
        const double *lo = lb ? lb : model->zeros.data();
        const double *hi = ub ? ub : model->infinity.data();
        // Ordinary CG batches need no per-column objects, names or integrality array.
        if (!kind && !model->ip && !names && model->kinds.empty() && model->colNames.empty() && !lb && !ub) {
            model->clearSavedBasis();
            return checked(SCIPlpiAddCols(model->lp, n, obj, lo, hi, nullptr, nz, beg, ind, val));
        }

        int first;
        ROUTEOPT_CHECK(getNumCol(&first));
        model->clearSavedBasis();
        std::vector<double> lower, upper;
        if (lb) { lower = bounds(n, lb, 0., inf); lo = lower.data(); }
        if (ub || kind) {
            upper = bounds(n, ub, inf, inf);
            if (!ub) for (int j = 0; j < n; ++j) if (kind[j] == 'B') upper[j] = 1.;
            hi = upper.data();
        }
        ROUTEOPT_CHECK(checked(SCIPlpiAddCols(model->lp, n, obj, lo, hi, names, nz, beg, ind, val)));
        if (names || !model->colNames.empty()) {
            model->colNames.resize(first+n);
            if (names) for (int j = 0; j < n; ++j) if (names[j]) model->colNames[first+j] = names[j];
        }
        if (!model->kinds.empty() || (kind && std::any_of(kind, kind+n, [](char type) { return type != 'C'; }))) {
            model->kinds.resize(first+n, 'C');
            if (kind) for (int j = 0; j < n; ++j) {
                model->kinds[first+j] = kind[j];
                model->integers += kind[j] != 'C';
            }
        }
        if (!model->ip) return 0;
        ROUTEOPT_CHECK(model->edit());
        for (int j = 0; j < n; ++j) {
            ROUTEOPT_CHECK(model->appendVar(kind ? kind[j] : 'C', obj[j], lo[j], hi[j], names ? names[j] : nullptr));
            if (nz) for (int k = beg[j]; k < (j+1 == n ? nz : beg[j+1]); ++k)
                ROUTEOPT_CHECK(checked(SCIPaddCoefLinear(model->ip, model->rows[ind[k]], model->vars.back(), val[k])));
        }
        return 0;
    }

    int Solver::addConstraints(int n, int nz, int *beg, int *ind, double *val, char *s, double *rhs, char **names) {
        if (!n) return 0;
        available = false;
        std::vector<double> lo(n), hi(n);
        rowBounds(n, s, rhs, SCIPlpiInfinity(model->lp), lo, hi);
        if (names || !model->rowNames.empty()) {
            int first;
            ROUTEOPT_CHECK(getNumRow(&first));
            model->rowNames.resize(first+n);
            if (names) for (int i = 0; i < n; ++i) if (names[i]) model->rowNames[first+i] = names[i];
        }
        if (model->ip) {
            ROUTEOPT_CHECK(model->edit());
            ROUTEOPT_CHECK(model->appendRows(n, nz, beg, ind, val, lo.data(), hi.data(), names));
        }
        {
            int curRows = 0, curCols = 0;
            if (SCIPlpiGetNRows(model->lp, &curRows) == SCIP_OKAY &&
                SCIPlpiGetNCols(model->lp, &curCols) == SCIP_OKAY &&
                !(model->savedRows == curRows && model->savedCols == curCols && !model->savedCStat.empty())) {
                if (!model->mip() && SCIPlpiWasSolved(model->lp)) {
                    model->savedCStat.resize(curCols);
                    model->savedRStat.resize(curRows);
                    if (SCIPlpiGetBase(model->lp, model->savedCStat.data(), model->savedRStat.data()) == SCIP_OKAY) {
                        model->savedRows = curRows;
                        model->savedCols = curCols;
                    } else {
                        model->clearSavedBasis();
                    }
                } else {
                    model->clearSavedBasis();
                }
            }
        }
        model->restoreAppendedBasis = false;
        if (checked(SCIPlpiAddRows(model->lp, n, lo.data(), hi.data(), names, nz, beg, ind, val))) {
            model->clearSavedBasis();
            return -1;
        }
        return 0;
    }

    int Solver::setVTypeArray(int first, int n, char *types) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        if (!n) return 0;
        model->clearSavedBasis();
        int nc;
        ROUTEOPT_CHECK(getNumCol(&nc));
        if (first < 0 || n < 0 || first > nc-n) return -1;
        model->kinds.resize(nc, 'C');
        for (int j = 0; j < n; ++j) {
            auto &old = model->kinds[first+j];
            model->integers += (types[j] != 'C') - (old != 'C');
            old = types[j];
        }
        if (!model->integers) model->kinds.clear();
        if (!model->ip) return 0;
        std::vector<double> lo(n), hi(n);
        ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(model->lp, first, first+n-1, lo.data(), hi.data())));
        for (int i = 0; i < n; ++i) {
            int j = first+i;
            SCIP_Bool infeasible = FALSE;
            auto type = types[i] == 'C' ? SCIP_VARTYPE_CONTINUOUS :
                        types[i] == 'B' ? SCIP_VARTYPE_BINARY : SCIP_VARTYPE_INTEGER;
            auto *ip = model->ip;
            if (type == SCIP_VARTYPE_BINARY)
                ROUTEOPT_CHECK(model->colBounds(j, std::max(lo[i],0.), std::min(hi[i],1.)));
            ROUTEOPT_CHECK(checked(SCIPchgVarType(ip, model->vars[j], type, &infeasible)));
            if (infeasible) return -1;
            if (type != SCIP_VARTYPE_BINARY) ROUTEOPT_CHECK(model->colBounds(j, lo[i], hi[i]));
        }
        return 0;
    }

    int Solver::delConstraints(int n, int *ids) {
        if (!n) return 0;
        available = false;
        ROUTEOPT_CHECK(model->edit());
        int nr;
        ROUTEOPT_CHECK(getNumRow(&nr));
        std::vector<int> mask(nr);
        for (int k = 0; k < n; ++k) {
            mask.at(ids[k]) = 1;
            if (model->ip) ROUTEOPT_CHECK(checked(SCIPdelCons(model->ip, model->rows[ids[k]])));
        }
        bool onlyAppended = !model->savedCStat.empty();
        for (int k = 0; onlyAppended && k < n; ++k) {
            if (ids[k] < model->savedRows) onlyAppended = false;
        }
        ROUTEOPT_CHECK(checked(SCIPlpiDelRowset(model->lp, mask.data())));
        compact(model->rows, mask);
        compact(model->rowNames, mask);
        if (!onlyAppended) {
            model->clearSavedBasis();
        } else {
            int nrNow = 0, ncNow = 0;
            if (SCIPlpiGetNRows(model->lp, &nrNow) == SCIP_OKAY &&
                SCIPlpiGetNCols(model->lp, &ncNow) == SCIP_OKAY &&
                nrNow == model->savedRows && ncNow == model->savedCols) {
                model->restoreAppendedBasis = false;
                if (SCIPlpiSetBase(model->lp, model->savedCStat.data(), model->savedRStat.data()) != SCIP_OKAY)
                    model->clearSavedBasis();
            }
        }
        return 0;
    }

    int Solver::delVars(int n, int *ids) {
        if (!n) return 0;
        available = false;
        model->clearSavedBasis();
        ROUTEOPT_CHECK(model->edit());
        int nc;
        ROUTEOPT_CHECK(getNumCol(&nc));
        std::vector<int> mask(nc), ind(model->rows.size());
        std::vector<double> val(ind.size());
        for (int k = 0; k < n; ++k) {
            int j = ids[k], nz, beg;
            mask.at(j) = 1;
            if (!model->kinds.empty()) model->integers -= model->kinds[j] != 'C';
            if (!model->ip) continue;
            auto *v = model->vars[j];
            if (!ind.empty()) {
                ROUTEOPT_CHECK(checked(SCIPlpiGetCols(model->lp, j, j, nullptr, nullptr, &nz, &beg, ind.data(), val.data())));
                for (int t = 0; t < nz; ++t)
                    ROUTEOPT_CHECK(checked(SCIPdelCoefLinear(model->ip, model->rows[ind[t]], v)));
            }
            SCIP_Bool deleted;
            ROUTEOPT_CHECK(checked(SCIPdelVar(model->ip, v, &deleted)));
            if (!deleted) return -1;
        }
        ROUTEOPT_CHECK(checked(SCIPlpiDelColset(model->lp, mask.data())));
        compact(model->vars, mask);
        compact(model->colNames, mask);
        if (model->integers) compact(model->kinds, mask);
        else model->kinds.clear();
        return 0;
    }

    namespace {
        int matrix(SCIP_LPI *lp, bool cols, int *nz, int *beg, int *ind, double *v, int i, int n) {
            if (n <= 0) { *nz = 0; return 0; }
            auto query = cols ? SCIPlpiGetCols : SCIPlpiGetRows;
            if (beg && ind && v) {
                ROUTEOPT_CHECK(checked(query(lp, i, i+n-1, nullptr, nullptr, nz, beg, ind, v)));
                sortSparseEntries(n, beg, *nz, ind, v);
                return 0;
            }
            int total;
            ROUTEOPT_CHECK(checked(SCIPlpiGetNNonz(lp, &total)));
            int size;
            ROUTEOPT_CHECK(checked(cols ? SCIPlpiGetNCols(lp,&size) : SCIPlpiGetNRows(lp,&size)));
            if (!i && n == size && !beg) { *nz = total; return 0; }
            std::vector<int> starts(n), index(total+1);
            std::vector<double> val(total+1);
            return checked(query(lp, i, i+n-1, nullptr, nullptr, nz, beg ? beg : starts.data(), index.data(), val.data()));
        }
    }
    int Solver::getVars(int *nz, int *beg, int *ind, double *v, int i, int n) const {
        return matrix(model->lp, true, nz, beg, ind, v, i, n);
    }
    int Solver::getConstraints(int *nz, int *beg, int *ind, double *v, int i, int n) const {
        return matrix(model->lp, false, nz, beg, ind, v, i, n);
    }
    int Solver::getCoeff(int i, int j, double &v) const { return checked(SCIPlpiGetCoef(model->lp, i, j, &v)); }
    int Solver::changeCoeffs(int n, int *rows, int *cols, double *val) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        bool touchedAppended = false;
        for (int k = 0; k < n; ++k) {
            int i = rows[k], j = cols[k];
            if (!model->savedCStat.empty()) {
                if (i < model->savedRows) model->clearSavedBasis();
                else touchedAppended = true;
            }
            ROUTEOPT_CHECK(checked(SCIPlpiChgCoef(model->lp, i, j, val[k])));
            if (model->ip) ROUTEOPT_CHECK(checked(SCIPchgCoefLinear(model->ip, model->rows[i], model->vars[j], val[k])));
        }
        if (touchedAppended && !model->savedCStat.empty()) model->restoreAppendedBasis = true;
        return 0;
    }

    int Solver::getObj(int i, int n, double *v) const {
        return checked(SCIPlpiGetObj(model->lp, i, i+n-1, v));
    }
    int Solver::changeObj(int i, int n, double *v) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        model->clearSavedBasis();
        if (model->ip) for (int k = 0; k < n; ++k) ROUTEOPT_CHECK(checked(SCIPchgVarObj(model->ip, model->vars[i+k], v[k])));
        return checked(SCIPlpiChgObj(model->lp, n, indices(i,n).data(), v));
    }
    int Solver::setModelSense(int v) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        model->clearSavedBasis();
        if (model->ip) ROUTEOPT_CHECK(checked(SCIPsetObjsense(model->ip, v == 1 ? SCIP_OBJSENSE_MINIMIZE : SCIP_OBJSENSE_MAXIMIZE)));
        return checked(SCIPlpiChgObjsen(model->lp, lpSense(v)));
    }

    int Solver::setRhs(int i, int n, char *s, double *rhs) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        auto *ip = model->ip;
        std::vector<double> lo(n), hi(n);
        rowBounds(n, s, rhs, SCIPlpiInfinity(model->lp), lo, hi);
        if (ip) for (int k = 0; k < n; ++k) {
            ROUTEOPT_CHECK(checked(SCIPchgLhsLinear(ip, model->rows[i+k], std::max(-SCIPinfinity(ip), lo[k]))));
            ROUTEOPT_CHECK(checked(SCIPchgRhsLinear(ip, model->rows[i+k], std::min(SCIPinfinity(ip), hi[k]))));
        }
        ROUTEOPT_CHECK(checked(SCIPlpiChgSides(model->lp, n, indices(i,n).data(), lo.data(), hi.data())));
        if (!model->savedCStat.empty()) {
            if (i < model->savedRows) model->clearSavedBasis();
            else model->restoreAppendedBasis = true;
        }
        return 0;
    }
    int Solver::getRhs(int i, int n, double *v) const {
        std::vector<double> lo(n), hi(n);
        ROUTEOPT_CHECK(checked(SCIPlpiGetSides(model->lp, i, i+n-1, lo.data(), hi.data())));
        return rowData(n, lo.data(), hi.data(), SCIPlpiInfinity(model->lp), nullptr, v);
    }
    int Solver::getSense(int i, int n, char *s) {
        std::vector<double> lo(n), hi(n);
        ROUTEOPT_CHECK(checked(SCIPlpiGetSides(model->lp, i, i+n-1, lo.data(), hi.data())));
        return rowData(n, lo.data(), hi.data(), SCIPlpiInfinity(model->lp), s, nullptr);
    }
    int Solver::getColLower(int j, double *v) const {
        double hi;
        ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(model->lp, j, j, v, &hi)));
        if (*v <= -SCIPlpiInfinity(model->lp)) *v = -SOLVER_INFINITY;
        return 0;
    }
    int Solver::getColUpper(int j, double *v) const {
        double lo;
        ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(model->lp, j, j, &lo, v)));
        if (*v >= SCIPlpiInfinity(model->lp)) *v = SOLVER_INFINITY;
        return 0;
    }
    int Solver::setColLower(int j, double v) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        model->clearSavedBasis();
        double lo, hi;
        ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(model->lp, j, j, &lo, &hi)));
        lo = std::max(v, -SCIPlpiInfinity(model->lp));
        if (model->ip) ROUTEOPT_CHECK(model->colBounds(j, lo, hi));
        return checked(SCIPlpiChgBounds(model->lp, 1, &j, &lo, &hi));
    }
    int Solver::setColUpper(int j, double v) {
        available = false;
        ROUTEOPT_CHECK(model->edit());
        model->clearSavedBasis();
        double lo, hi;
        ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(model->lp, j, j, &lo, &hi)));
        hi = std::min(v, SCIPlpiInfinity(model->lp));
        if (model->ip) ROUTEOPT_CHECK(model->colBounds(j, lo, hi));
        return checked(SCIPlpiChgBounds(model->lp, 1, &j, &lo, &hi));
    }

    int Solver::solve(int method) const {
        auto *lp = model->lp;
        if (!model->mip()) {
            if (settingsChanged) {
                ROUTEOPT_CHECK(checked(SCIPlpiSetRealpar(lp, SCIP_LPPAR_FEASTOL, options.feasibility)));
                ROUTEOPT_CHECK(checked(SCIPlpiSetRealpar(lp, SCIP_LPPAR_LPTILIM, options.seconds)));
                settingsChanged = false;
            }
            if (model->restoreAppendedBasis) {
                model->restoreAppendedBasis = false;
                int nrNow = 0, ncNow = 0;
                if (!model->savedCStat.empty() &&
                    SCIPlpiGetNRows(lp, &nrNow) == SCIP_OKAY &&
                    SCIPlpiGetNCols(lp, &ncNow) == SCIP_OKAY &&
                    ncNow == model->savedCols && nrNow >= model->savedRows) {
                    std::vector<int> rstat = model->savedRStat;
                    rstat.resize(nrNow, SCIP_BASESTAT_BASIC);
                    if (SCIPlpiSetBase(lp, model->savedCStat.data(), rstat.data()) != SCIP_OKAY)
                        model->clearSavedBasis();
                }
            }
            auto lpConclusive = [&]() {
                return SCIPlpiIsOptimal(lp) || SCIPlpiIsTimelimExc(lp) ||
                       SCIPlpiIsPrimalInfeasible(lp) || SCIPlpiIsPrimalUnbounded(lp) ||
                       SCIPlpiIsDualInfeasible(lp);
            };
            SCIP_RETCODE rc;
            if (method == SOLVER_BARRIER && SCIPlpiHasBarrierSolve())
                rc = SCIPlpiSolveBarrier(lp, options.crossover != SOLVER_CROSSOVER_DOWN);
            else if (method == SOLVER_PRIMAL_SIMPLEX)
                rc = SCIPlpiSolvePrimal(lp);
            else {
                if (method == SOLVER_BARRIER) warnNoBarrierOnce();
                rc = SCIPlpiSolveDual(lp);
            }
            // SoPlex can return SCIP_LPERROR (-6) or stall numerically on a stale basis after
            // heavy column deletions and cut additions (e.g., CVRP master LPs with 1e8 artificial
            // columns). Clear the LPI state once and retry with dual, then primal simplex.
            if (rc == SCIP_LPERROR || (rc == SCIP_OKAY && !lpConclusive())) {
                model->clearSavedBasis();
                ROUTEOPT_CHECK(checked(SCIPlpiClearState(lp)));
                rc = SCIPlpiSolveDual(lp);
            }
            if (rc == SCIP_LPERROR || (rc == SCIP_OKAY && !lpConclusive())) {
                ROUTEOPT_CHECK(checked(SCIPlpiClearState(lp)));
                rc = SCIPlpiSolvePrimal(lp);
            }
            ROUTEOPT_CHECK(checked(rc));

            available = SCIPlpiIsOptimal(lp);
            if (available) status = SOLVER_OPTIMAL;
            else if (SCIPlpiIsTimelimExc(lp)) status = SOLVER_TIME_LIMIT;
            else if (SCIPlpiIsPrimalInfeasible(lp)) status = SOLVER_MIP_INFEASIBLE;
            else if (SCIPlpiIsPrimalUnbounded(lp)) status = SOLVER_UNBOUNDED;
            else if (SCIPlpiIsDualInfeasible(lp)) {
                int nc = 0;
                ROUTEOPT_CHECK(checked(SCIPlpiGetNCols(lp, &nc)));
                std::vector<double> lo(nc), hi(nc);
                if (nc) ROUTEOPT_CHECK(checked(SCIPlpiGetBounds(lp, 0, nc - 1, lo.data(), hi.data())));
                status = allFiniteBounds(nc, lo.data(), hi.data(), SCIPlpiInfinity(lp))
                         ? SOLVER_MIP_INFEASIBLE : SOLVER_INF_OR_UNBD;
            } else status = SOLVER_NUMERIC;
            return 0;
        }

        ROUTEOPT_CHECK(model->ensureIP(env->log));
        auto *ip = model->ip;
        // Re-solving after changing MIP limits/gap/tolerances requires returning to PROBLEM stage.
        if (settingsChanged) ROUTEOPT_CHECK(model->edit());
        SCIPsetMessagehdlrQuiet(ip, !options.output);
        ROUTEOPT_CHECK(checked(SCIPsetRealParam(ip, "limits/gap", options.gap)));
        ROUTEOPT_CHECK(checked(SCIPsetRealParam(ip, "numerics/feastol",
                                                std::min(options.feasibility, options.integrality))));
        if (options.threads)
            ROUTEOPT_CHECK(checked(SCIPsetIntParam(ip, "parallel/maxnthreads", options.threads)));
        ROUTEOPT_CHECK(checked(SCIPsetRealParam(ip, "limits/time", std::min(options.seconds, SCIPinfinity(ip)))));
        const int sense = static_cast<int>(SCIPgetObjsense(ip));
        double cutoff = options.cutoff == SOLVER_INFINITY ? sense*SCIPinfinity(ip) : options.cutoff;
        if (SCIPgetObjlimit(ip) != cutoff) {
            ROUTEOPT_CHECK(model->edit());
            ROUTEOPT_CHECK(checked(SCIPsetObjlimit(ip, cutoff)));
        }
        settingsChanged = false;
        ROUTEOPT_CHECK(checked(SCIPsolve(ip)));
        switch (SCIPgetStatus(ip)) {
            case SCIP_STATUS_OPTIMAL:
            case SCIP_STATUS_GAPLIMIT: status = SOLVER_OPTIMAL; break;
            case SCIP_STATUS_INFEASIBLE: status = SOLVER_MIP_INFEASIBLE; break;
            case SCIP_STATUS_UNBOUNDED: status = SOLVER_UNBOUNDED; break;
            case SCIP_STATUS_INFORUNBD: {
                bool bounded = true;
                const double inf = SCIPinfinity(ip);
                for (SCIP_VAR *v : model->vars) {
                    if (SCIPvarGetType(v) == SCIP_VARTYPE_BINARY) continue;
                    if (SCIPvarGetLbOriginal(v) <= -inf || SCIPvarGetUbOriginal(v) >= inf) {
                        bounded = false;
                        break;
                    }
                }
                status = bounded ? SOLVER_MIP_INFEASIBLE : SOLVER_INF_OR_UNBD;
                break;
            }
            case SCIP_STATUS_TIMELIMIT: status = SOLVER_TIME_LIMIT; break;
            default: status = SOLVER_INTERRUPTED;
        }
        auto *best = SCIPgetBestSol(ip);
        available = best && sense*(SCIPgetSolOrigObj(ip, best) - cutoff) <= 0;
        if (!available && status == SOLVER_OPTIMAL) status = SOLVER_CUTOFF;
        return 0;
    }

    int Solver::getObjVal(double *v) const {
        if (!available) return -1;
        if (model->mip()) *v = SCIPgetSolOrigObj(model->ip, SCIPgetBestSol(model->ip));
        else {
            ROUTEOPT_CHECK(checked(SCIPlpiGetObjval(model->lp, v)));
            *v += model->offset;
        }
        return 0;
    }

    namespace {
        int getSolution(SOLVERmodel *m, int field, int i, int n, double *out) {
            int size;
            ROUTEOPT_CHECK(checked(field == 0 || field == 3 ? SCIPlpiGetNCols(m->lp, &size) : SCIPlpiGetNRows(m->lp, &size)));
            if (i < 0 || n < 0 || i > size-n) return -1;
            std::vector<double> buf(n == size ? 0 : size);
            double *values[4]{};
            values[field] = buf.empty() ? out : buf.data();
            ROUTEOPT_CHECK(checked(SCIPlpiGetSol(m->lp, nullptr, values[0], values[1], values[2], values[3])));
            if (!buf.empty()) std::copy_n(buf.data()+i, n, out);
            return 0;
        }
    }

    int Solver::getX(int i, int n, double *v) const {
        if (!available) return -1;
        if (!model->mip()) return getSolution(model, 0, i, n, v);
        return checked(SCIPgetSolVals(model->ip, SCIPgetBestSol(model->ip), n, model->vars.data()+i, v));
    }
    int Solver::getDual(int i, int n, double *v) const {
        return available && !model->mip() ? getSolution(model, 1, i, n, v) : -1;
    }
    int Solver::getRC(int i, int n, double *v) const {
        return available && !model->mip() ? getSolution(model, 3, i, n, v) : -1;
    }
    int Solver::getSlack(int i, int n, double *v) const {
        if (!available) return -1;
        std::vector<double> activity(n);
        if (!model->mip()) ROUTEOPT_CHECK(getSolution(model, 2, i, n, activity.data()));
        else {
            auto *best = SCIPgetBestSol(model->ip);
            for (int k = 0; k < n; ++k)
                activity[k] = SCIPgetActivityLinear(model->ip, model->rows[i+k], best);
        }
        ROUTEOPT_CHECK(getRhs(i, n, v));
        for (int k = 0; k < n; ++k) v[k] -= activity[k];
        return 0;
    }

    int Solver::getVBasis(int i, int n, int *v) const {
        int nc; ROUTEOPT_CHECK(getNumCol(&nc));
        std::vector<int> b(nc);
        ROUTEOPT_CHECK(checked(SCIPlpiGetBase(model->lp, b.data(), nullptr)));
        return readBasis(b, true, i, n, v);
    }
    int Solver::getCBasis(int i, int n, int *v) const {
        int nr; ROUTEOPT_CHECK(getNumRow(&nr));
        std::vector<int> b(nr);
        ROUTEOPT_CHECK(checked(SCIPlpiGetBase(model->lp, nullptr, b.data())));
        return readBasis(b, false, i, n, v);
    }
    int Solver::setVBasis(int i, int n, int *v) {
        model->clearSavedBasis();
        int nc, nr;
        ROUTEOPT_CHECK(getNumCol(&nc));
        ROUTEOPT_CHECK(getNumRow(&nr));
        std::vector<int> cols(nc), rows(nr);
        ROUTEOPT_CHECK(checked(SCIPlpiGetBase(model->lp, cols.data(), rows.data())));
        ROUTEOPT_CHECK(writeBasis(cols, true, i, n, v));
        return checked(SCIPlpiSetBase(model->lp, cols.data(), rows.data()));
    }
    int Solver::setCBasis(int i, int n, int *v) {
        model->clearSavedBasis();
        int nc, nr;
        ROUTEOPT_CHECK(getNumCol(&nc));
        ROUTEOPT_CHECK(getNumRow(&nr));
        std::vector<int> cols(nc), rows(nr);
        ROUTEOPT_CHECK(checked(SCIPlpiGetBase(model->lp, cols.data(), rows.data())));
        ROUTEOPT_CHECK(writeBasis(rows, false, i, n, v));
        std::vector<char> s(n);
        ROUTEOPT_CHECK(getSense(i, n, s.data()));
        for (int k = 0; k < n; ++k) if (v[k] == -1 && s[k] == '<') rows[i+k] = SCIP_BASESTAT_UPPER;
        return checked(SCIPlpiSetBase(model->lp, cols.data(), rows.data()));
    }

    int Solver::write(const char *file) const {
        if (!model->mip() && !model->ip) return checked(SCIPlpiWriteLP(model->lp, file));
        ROUTEOPT_CHECK(model->ensureIP(env->log));
        return checked(SCIPwriteOrigProblem(model->ip, file, nullptr, FALSE));
    }

    int Solver::readModel(const char *file) {
        ROUTEOPT_CHECK(newModel("read", 0, nullptr, nullptr, nullptr, nullptr, nullptr));
        ROUTEOPT_CHECK(model->openIP(env->log));
        auto *ip = model->ip;
        SCIPsetMessagehdlrQuiet(ip, !options.output);
        ROUTEOPT_CHECK(checked(SCIPreadProb(ip, file, nullptr)));
        const int nc = SCIPgetNOrigVars(ip), nr = SCIPgetNOrigConss(ip);
        model->offset = SCIPgetOrigObjoffset(ip);
        model->kinds.resize(nc);
        model->varId = nc;
        model->rowId = nr;
        const int sense = static_cast<int>(SCIPgetObjsense(ip));
        ROUTEOPT_CHECK(checked(SCIPlpiChgObjsen(model->lp, lpSense(sense))));
        std::unordered_map<SCIP_VAR *, int> ids;
        std::vector<double> obj(nc), lo(nc), hi(nc);
        for (int j = 0; j < nc; ++j) {
            auto *v = SCIPgetOrigVars(ip)[j];
            model->vars.push_back(v);
            ids[v] = j;
            model->kinds[j] = SCIPvarGetType(v) == SCIP_VARTYPE_CONTINUOUS ? 'C' :
                              SCIPvarGetType(v) == SCIP_VARTYPE_BINARY ? 'B' : 'I';
            model->integers += model->kinds[j] != 'C';
            obj[j] = SCIPvarGetObj(v);
            lo[j] = SCIPvarGetLbOriginal(v) <= -SCIPinfinity(ip) ? -SCIPlpiInfinity(model->lp) : SCIPvarGetLbOriginal(v);
            hi[j] = SCIPvarGetUbOriginal(v) >= SCIPinfinity(ip) ? SCIPlpiInfinity(model->lp) : SCIPvarGetUbOriginal(v);
        }
        ROUTEOPT_CHECK(checked(SCIPlpiAddCols(model->lp,nc,obj.data(),lo.data(),hi.data(),nullptr,0,nullptr,nullptr,nullptr)));
        for (int i = 0; i < nr; ++i) {
            auto *c = SCIPgetOrigConss(ip)[i];
            if (std::string(SCIPconshdlrGetName(SCIPconsGetHdlr(c))) != "linear") return -1;
            model->rows.push_back(c);
            int nz = SCIPgetNVarsLinear(ip, c), beg = 0;
            std::vector<int> ind(nz);
            for (int k = 0; k < nz; ++k) ind[k] = ids.at(SCIPgetVarsLinear(ip,c)[k]);
            double lhs = SCIPgetLhsLinear(ip,c), rhs = SCIPgetRhsLinear(ip,c);
            if (lhs <= -SCIPinfinity(ip)) lhs = -SCIPlpiInfinity(model->lp);
            if (rhs >= SCIPinfinity(ip)) rhs = SCIPlpiInfinity(model->lp);
            ROUTEOPT_CHECK(checked(SCIPlpiAddRows(model->lp,1,&lhs,&rhs,nullptr,nz,&beg,ind.data(),SCIPgetValsLinear(ip,c))));
        }
        return 0;
    }

    SOLVERmodel *Solver::copyModel() const {
        auto child = std::make_unique<SOLVERmodel>();
        auto ensure = [](SCIP_RETCODE code) {
            if (checked(code)) throw std::runtime_error("Cannot copy SCIP LP");
        };
        auto *lp = model->lp;
        int nc, nr, nz;
        SCIP_OBJSEN sense;
        ensure(SCIPlpiGetNCols(lp, &nc));
        ensure(SCIPlpiGetNRows(lp, &nr));
        ensure(SCIPlpiGetNNonz(lp, &nz));
        ensure(SCIPlpiGetObjsen(lp, &sense));
        child->name = model->name;
        child->offset = model->offset;
        child->kinds = model->kinds;
        child->integers = model->integers;
        child->colNames = model->colNames;
        child->rowNames = model->rowNames;
        ensure(SCIPlpiCreate(&child->lp, nullptr, child->name.c_str(), sense));
        std::vector<double> obj(nc), lo(nc), hi(nc), lhs(nr), rhs(nr), val(nz+1);
        std::vector<int> beg(nc), ind(nz+1);
        if (nc) {
            ensure(SCIPlpiGetObj(lp, 0, nc-1, obj.data()));
            ensure(SCIPlpiGetCols(lp, 0, nc-1, lo.data(), hi.data(), &nz, beg.data(), ind.data(), val.data()));
        }
        if (nr) ensure(SCIPlpiGetSides(lp, 0, nr-1, lhs.data(), rhs.data()));
        ensure(SCIPlpiLoadColLP(child->lp, sense, nc, obj.data(), lo.data(), hi.data(), nullptr,
                                nr, lhs.data(), rhs.data(), nullptr, nz, beg.data(), ind.data(), val.data()));
        if (nc && nr && SCIPlpiWasSolved(lp) && SCIPlpiIsOptimal(lp)) {
            std::vector<int> cols(nc), rows(nr);
            ensure(SCIPlpiGetBase(lp, cols.data(), rows.data()));
            ensure(SCIPlpiSetBase(child->lp, cols.data(), rows.data()));
        }
        return child.release();
    }
}
