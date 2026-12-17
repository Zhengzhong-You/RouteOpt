// RouteOpt - GPL-3.0
#include "native.hpp"
#include <CbcModel.hpp>
#include <CoinMpsIO.hpp>
#include <OsiClpSolverInterface.hpp>
#include <filesystem>
#include <cstdio>
#include <cstring>
#include <memory>

namespace RouteOpt {
    struct SOLVERenv {};

    struct SOLVERmodel {
        std::unique_ptr<OsiClpSolverInterface> root{std::make_unique<OsiClpSolverInterface>()};
        std::unique_ptr<CbcModel> ip;
        // OsiClp does not invalidate its row cache after modifyCoefficient().
        std::unique_ptr<CoinPackedMatrix> byRow;
        int integers = 0;
        bool searched = false;
        std::vector<CoinBigIndex> starts;
        std::vector<double> zeros, infinity;
        // Preserve original bounds across a temporary binary restriction.
        std::vector<char> kind;
        std::vector<double> lower, upper;

        OsiClpSolverInterface &osi() const {
            return root ? *root : dynamic_cast<OsiClpSolverInterface &>(*ip->solver());
        }
        ClpSimplex &lp() const { return *osi().getModelPtr(); }

        void edit() {
            if (searched) {
                ip->resetModel();
                searched = false;
            }
        }

        const CoinBigIndex *sparseStarts(int n, int nz, const int *beg) {
            starts.resize(n+1);
            if (nz) std::copy_n(beg, n, starts.data());
            else std::fill_n(starts.data(), n, 0);
            starts[n] = nz;
            return starts.data();
        }

        void setBounds(int j, double lo, double hi) {
            if (!kind.empty() && kind[j] == 'B') {
                lower[j] = lo;
                upper[j] = hi;
                lo = std::max(0., lo);
                hi = std::min(1., hi);
            }
            osi().setColBounds(j, lo, hi);
        }
    };

    namespace {
        bool lpFile(const char *file) {
            auto ext = std::filesystem::path(file).extension();
            return ext == ".lp" || ext == ".LP";
        }
        int copyValues(const double *source, int size, int i, int n, double *v) {
            if (i < 0 || n < 0 || i > size-n || (n && !source)) return -1;
            if (n) std::copy_n(source+i, n, v);
            return 0;
        }
        int matrix(const CoinPackedMatrix &a, int *nz, int *beg, int *ind, double *v, int i, int n) {
            if (i < 0 || n < 0 || i > a.getMajorDim()-n) return -1;
            *nz = 0;
            if (!beg && !i && n == a.getMajorDim()) {
                *nz = a.getNumElements();
                return 0;
            }
            auto start = a.getVectorStarts();
            auto len = a.getVectorLengths();
            for (int k = i; k < i+n; ++k) {
                if (beg) {
                    beg[k-i] = *nz;
                    if (len[k]) {
                        std::copy_n(a.getIndices()+start[k], len[k], ind+*nz);
                        std::copy_n(a.getElements()+start[k], len[k], v+*nz);
                    }
                }
                *nz += len[k];
            }
            return 0;
        }
        int basisCode(ClpSimplex::Status s) {
            if (s == ClpSimplex::basic) return 0;
            if (s == ClpSimplex::atUpperBound) return -2;
            if (s == ClpSimplex::atLowerBound || s == ClpSimplex::isFixed) return -1;
            return -3;
        }
    }

    int Solver::loadEnv(const char *) { env = new SOLVERenv; return 0; }
    void Solver::freeEnv() { delete env; env = nullptr; }
    int Solver::freeModel() { delete model; model = nullptr; available = false; return 0; }

    int Solver::newModel(const char *name, int n, double *obj, double *lb, double *ub, char *kind, char **names) {
        options = defaults;
        settingsChanged = true;
        available = false;
        model = new SOLVERmodel;
        model->osi().messageHandler()->setLogLevel(options.output);
        model->lp().setLogLevel(options.output);
        if (name) model->osi().setStrParam(OsiProbName, name);
        return addVars(n, 0, nullptr, nullptr, nullptr, obj, lb, ub, kind, names);
    }

    SOLVERmodel *Solver::copyModel() const {
        auto child = std::make_unique<SOLVERmodel>();
        *child->root = model->osi();
        child->kind = model->kind;
        child->integers = model->integers;
        child->lower = model->lower;
        child->upper = model->upper;
        return child.release();
    }

    int Solver::readModel(const char *file) {
        ROUTEOPT_CHECK(newModel(nullptr, 0, nullptr, nullptr, nullptr, nullptr, nullptr));
        auto &osi = model->osi();
        ROUTEOPT_CHECK(lpFile(file) ? osi.readLp(file) : osi.readMps(file, ""));
        for (int j = 0; j < osi.getNumCols(); ++j) {
            if (!osi.isInteger(j)) continue;
            model->kind.resize(osi.getNumCols(), 'C');
            model->kind[j] = 'I';
            ++model->integers;
        }
        return 0;
    }

    int Solver::write(const char *file) const {
        if (!lpFile(file)) {
            // OsiClp's default writer appends .gz. Honor the exact file name.
            auto &lp = model->lp();
            CoinMpsIO writer;
            std::vector<char> integer(lp.numberColumns());
            std::vector<double> obj(lp.numberColumns());
            for (int j = 0; j < lp.numberColumns(); ++j) {
                integer[j] = model->osi().isInteger(j);
                obj[j] = lp.optimizationDirection() * lp.getObjCoefficients()[j];
            }
            writer.setMpsData(*lp.matrix(), COIN_DBL_MAX, lp.columnLower(), lp.columnUpper(),
                              obj.data(), integer.data(), lp.rowLower(), lp.rowUpper(), nullptr, nullptr);
            writer.setObjectiveOffset(lp.optimizationDirection() * lp.objectiveOffset());
            return writer.writeMps(file, 0, 1);
        }
        auto *fp = std::fopen(file, "w+b");
        if (!fp) return -1;
        model->osi().writeLp(fp, 1e-10, 10, 15, model->osi().getObjSense(), false);
        // CoinLpIO writes a Minimize header even when asked for maximization coefficients.
        if (model->osi().getObjSense() < 0) {
            std::rewind(fp);
            char line[256];
            while (std::fgets(line, sizeof(line), fp)) {
                if (std::strncmp(line, "Minimize", 8) != 0) continue;
                std::fseek(fp, -static_cast<long>(std::strlen(line)), SEEK_CUR);
                std::fputs("Maximize", fp);
                break;
            }
        }
        return std::fclose(fp);
    }

    int Solver::getNumCol(int *n) const { *n = model->lp().numberColumns(); return 0; }
    int Solver::getNumRow(int *n) const { *n = model->lp().numberRows(); return 0; }

    int Solver::addVars(int n, int nz, int *beg, int *ind, double *val, double *obj,
                        double *lb, double *ub, char *kind, char **names) {
        if (!n) return 0;
        available = false;
        model->edit();
        auto &osi = model->osi();
        int first = osi.getNumCols();
        model->byRow.reset();
        if ((!lb || !obj) && int(model->zeros.size()) < n) model->zeros.resize(n);
        if (!ub && int(model->infinity.size()) < n) model->infinity.resize(n, COIN_DBL_MAX);
        osi.addCols(n, model->sparseStarts(n, nz, beg), ind, val, lb ? lb : model->zeros.data(),
                    ub ? ub : model->infinity.data(), obj ? obj : model->zeros.data());
        if (!ub && kind) for (int k = 0; k < n; ++k) if (kind[k] == 'B') osi.setColUpper(first+k, 1.);
        if (names) for (int k = 0; k < n; ++k) if (names[k]) osi.setColName(first+k, names[k]);
        if (!model->kind.empty()) model->kind.resize(first+n, 'C');
        return kind ? setVTypeArray(first, n, kind) : 0;
    }

    int Solver::addConstraints(int n, int nz, int *beg, int *ind, double *val, char *s, double *rhs, char **names) {
        if (!n) return 0;
        available = false;
        model->edit();
        auto &osi = model->osi();
        int first = osi.getNumRows();
        model->byRow.reset();
        std::vector<double> lo(n), hi(n);
        rowBounds(n, s, rhs, COIN_DBL_MAX, lo, hi);
        osi.addRows(n, model->sparseStarts(n, nz, beg), ind, val, lo.data(), hi.data());
        if (names) for (int k = 0; k < n; ++k) if (names[k]) osi.setRowName(first+k, names[k]);
        return 0;
    }

    int Solver::setVTypeArray(int i, int n, char *kind) {
        available = false;
        auto &osi = model->osi();
        int nc = osi.getNumCols();
        if (i < 0 || n < 0 || i > nc-n) return -1;
        model->edit();
        // CBC caches branching objects by column index across searches.
        if (model->ip) model->ip->deleteObjects(false);
        model->kind.resize(nc, 'C');
        for (int k = 0; k < n; ++k) {
            int j = i+k;
            char &old = model->kind[j];
            if (old == kind[k]) continue;
            if (old == 'B') osi.setColBounds(j, model->lower[j], model->upper[j]);
            if (kind[k] == 'B') {
                model->lower.resize(nc);
                model->upper.resize(nc);
                double lo = model->lower[j] = osi.getColLower()[j];
                double hi = model->upper[j] = osi.getColUpper()[j];
                osi.setColBounds(j, std::max(0., lo), std::min(1., hi));
            }
            if (kind[k] == 'C') osi.setContinuous(j);
            else osi.setInteger(j);
            model->integers += (kind[k] != 'C') - (old != 'C');
            old = kind[k];
        }
        if (!model->integers) model->kind.clear();
        return 0;
    }

    int Solver::delVars(int n, int *ids) {
        if (!n) return 0;
        available = false;
        model->edit();
        if (model->ip) model->ip->deleteObjects(false);
        if (!model->kind.empty()) {
            std::vector<bool> del(model->kind.size());
            for (int k = 0; k < n; ++k) del.at(ids[k]) = true;
            size_t next = 0;
            for (size_t j = 0; j < del.size(); ++j) {
                if (del[j]) { model->integers -= model->kind[j] != 'C'; continue; }
                if (model->kind[j] == 'B') {
                    model->lower[next] = model->lower[j];
                    model->upper[next] = model->upper[j];
                }
                model->kind[next++] = model->kind[j];
            }
            model->kind.resize(model->integers ? next : 0);
        }
        model->byRow.reset();
        model->osi().deleteCols(n, ids);
        return 0;
    }
    int Solver::delConstraints(int n, int *ids) {
        available = false;
        if (n) {
            model->edit();
            model->byRow.reset();
            model->osi().deleteRows(n, ids);
        }
        return 0;
    }
    int Solver::getVars(int *nz, int *beg, int *ind, double *v, int i, int n) const {
        return matrix(*model->lp().matrix(), nz, beg, ind, v, i, n);
    }
    int Solver::getConstraints(int *nz, int *beg, int *ind, double *v, int i, int n) const {
        if (!beg && i == 0 && n == model->lp().numberRows()) {
            *nz = model->lp().getNumElements();
            return 0;
        }
        if (!model->byRow) {
            model->byRow = std::make_unique<CoinPackedMatrix>();
            model->byRow->reverseOrderedCopyOf(*model->lp().matrix());
        }
        return matrix(*model->byRow, nz, beg, ind, v, i, n);
    }
    int Solver::changeCoeffs(int n, int *rows, int *cols, double *v) {
        available = false;
        model->edit();
        model->byRow.reset();
        for (int k = 0; k < n; ++k) model->osi().modifyCoefficient(rows[k], cols[k], v[k]);
        return 0;
    }
    int Solver::getCoeff(int i, int j, double &v) const {
        v = model->lp().matrix()->getCoefficient(i, j);
        return 0;
    }
    int Solver::changeObj(int i, int n, double *v) {
        available = false;
        model->edit();
        for (int k = 0; k < n; ++k) model->osi().setObjCoeff(i+k, v[k]);
        return 0;
    }
    int Solver::getObj(int i, int n, double *v) const {
        auto &lp = model->lp();
        return copyValues(lp.getObjCoefficients(), lp.numberColumns(), i, n, v);
    }
    int Solver::setModelSense(int v) {
        available = false;
        model->edit();
        model->osi().setObjSense(v);
        return 0;
    }
    int Solver::setRhs(int i, int n, char *s, double *rhs) {
        available = false;
        model->edit();
        for (int k = 0; k < n; ++k)
            model->osi().setRowBounds(i+k, s[k] == '<' ? -COIN_DBL_MAX : rhs[k], s[k] == '>' ? COIN_DBL_MAX : rhs[k]);
        return 0;
    }
    int Solver::getRhs(int i, int n, double *v) const {
        auto &lp = model->lp();
        return rowData(n, lp.rowLower()+i, lp.rowUpper()+i, SOLVER_INFINITY, nullptr, v);
    }
    int Solver::getSense(int i, int n, char *s) {
        auto &lp = model->lp();
        return rowData(n, lp.rowLower()+i, lp.rowUpper()+i, SOLVER_INFINITY, s, nullptr);
    }
    int Solver::getColLower(int j, double *v) const {
        *v = !model->kind.empty() && model->kind[j] == 'B' ? model->lower[j] : model->lp().columnLower()[j];
        *v = std::max(-SOLVER_INFINITY, *v);
        return 0;
    }
    int Solver::getColUpper(int j, double *v) const {
        *v = !model->kind.empty() && model->kind[j] == 'B' ? model->upper[j] : model->lp().columnUpper()[j];
        *v = std::min(SOLVER_INFINITY, *v);
        return 0;
    }
    int Solver::setColLower(int j, double v) {
        available = false;
        model->edit();
        double hi;
        ROUTEOPT_CHECK(getColUpper(j, &hi));
        model->setBounds(j, v, hi);
        return 0;
    }
    int Solver::setColUpper(int j, double v) {
        available = false;
        model->edit();
        double lo;
        ROUTEOPT_CHECK(getColLower(j, &lo));
        model->setBounds(j, lo, v);
        return 0;
    }

    int Solver::solve(int method) const {
        if (!model->integers) {
            auto &lp = model->lp();
            if (settingsChanged || lastMethod == MIP_METHOD) {
                lp.setLogLevel(options.output);
                lp.setPrimalTolerance(options.feasibility);
                if (options.seconds == SOLVER_INFINITY) lp.setMaximumWallSeconds(-1);
                settingsChanged = false;
            }
            lastMethod = method;
            if (options.seconds < SOLVER_INFINITY) lp.setMaximumWallSeconds(options.seconds);
            if (method == SOLVER_BARRIER) {
                lp.barrier(options.crossover != SOLVER_CROSSOVER_DOWN);
                if (!lp.isProvenOptimal() && lp.status() != 3 && lp.status() != 5) lp.dual();
            } else if (method == SOLVER_PRIMAL_SIMPLEX) lp.primal();
            else lp.dual();
            if (lp.isProvenOptimal()) { status = SOLVER_OPTIMAL; available = true; }
            else if (lp.secondaryStatus() == 11) status = SOLVER_INF_OR_UNBD;
            else if (lp.isProvenPrimalInfeasible()) status = SOLVER_MIP_INFEASIBLE;
            else if (lp.isProvenDualInfeasible()) status = SOLVER_UNBOUNDED;
            else if (lp.secondaryStatus() == 9) status = SOLVER_TIME_LIMIT;
            else if (lp.status() == 4) status = SOLVER_NUMERIC;
            else status = SOLVER_INTERRUPTED;
            return 0;
        }

        model->edit();
        if (!model->ip) {
            model->ip = std::make_unique<CbcModel>();
            OsiSolverInterface *root = model->root.release();
            model->ip->assignSolver(root);
        }
        auto &ip = *model->ip;
        lastMethod = MIP_METHOD;
        ip.setLogLevel(options.output);
        ip.solver()->messageHandler()->setLogLevel(options.output);
        ip.solver()->setDblParam(OsiPrimalTolerance, options.feasibility);
        ip.setIntegerTolerance(options.integrality);
        ip.setAllowableFractionGap(options.gap);
        ip.setNumberThreads(options.threads > 1 ? options.threads : 0);
        ip.setMaximumSeconds(options.seconds);
        const double sense = ip.solver()->getObjSense();
        ip.setCutoff(options.cutoff == SOLVER_INFINITY ? sense * COIN_DBL_MAX : options.cutoff);
        // CBC can return a working solver whose bounds are fixed at the incumbent.
        const int nc = ip.getNumCols();
        std::vector<double> lo(ip.getColLower(), ip.getColLower()+nc), hi(ip.getColUpper(), ip.getColUpper()+nc);
        ip.branchAndBound();
        model->searched = true;
        available = ip.bestSolution() != nullptr;
        if (ip.isProvenOptimal()) status = SOLVER_OPTIMAL;
        else if (ip.isSecondsLimitReached()) status = SOLVER_TIME_LIMIT;
        else if (ip.isProvenDualInfeasible()) status = SOLVER_UNBOUNDED;
        else if (ip.isProvenInfeasible()) status = SOLVER_MIP_INFEASIBLE;
        else if (ip.isAbandoned()) status = SOLVER_NUMERIC;
        else status = SOLVER_INTERRUPTED;
        ip.solver()->setColLower(lo.data());
        ip.solver()->setColUpper(hi.data());
        return 0;
    }

    int Solver::getObjVal(double *v) const {
        if (!available) return -1;
        *v = model->integers ? model->ip->getObjValue() : model->lp().objectiveValue();
        return 0;
    }
    int Solver::getX(int i, int n, double *v) const {
        if (!available) return -1;
        auto &lp = model->lp();
        return copyValues(model->integers ? model->ip->bestSolution() : lp.primalColumnSolution(),
                          lp.numberColumns(), i, n, v);
    }
    int Solver::getDual(int i, int n, double *v) const {
        if (!available || model->integers) return -1;
        auto &lp = model->lp();
        return copyValues(lp.dualRowSolution(), lp.numberRows(), i, n, v);
    }
    int Solver::getRC(int i, int n, double *v) const {
        if (!available || model->integers) return -1;
        auto &lp = model->lp();
        return copyValues(lp.dualColumnSolution(), lp.numberColumns(), i, n, v);
    }
    int Solver::getSlack(int i, int n, double *v) const {
        if (!available) return -1;
        ROUTEOPT_CHECK(getRhs(i, n, v));
        auto &lp = model->lp();
        auto *activity = lp.primalRowSolution();
        std::vector<double> mipActivity;
        if (model->integers) {
            mipActivity.resize(lp.numberRows());
            lp.matrix()->times(model->ip->bestSolution(), mipActivity.data());
            activity = mipActivity.data();
        }
        for (int k = 0; k < n; ++k) v[k] -= activity[i+k];
        return 0;
    }

    int Solver::getVBasis(int i, int n, int *v) const {
        auto &lp = model->lp();
        if (!lp.statusExists()) return -1;
        for (int k = 0; k < n; ++k) v[k] = basisCode(lp.getColumnStatus(i+k));
        return 0;
    }
    int Solver::getCBasis(int i, int n, int *v) const {
        auto &lp = model->lp();
        if (!lp.statusExists()) return -1;
        for (int k = 0; k < n; ++k) v[k] = lp.getRowStatus(i+k) == ClpSimplex::basic ? 0 : -1;
        return 0;
    }
    int Solver::setVBasis(int i, int n, int *v) {
        auto &lp = model->lp();
        if (!lp.statusExists()) lp.createStatus();
        for (int k = 0; k < n; ++k)
            lp.setColumnStatus(i+k, v[k] == 0 ? ClpSimplex::basic : v[k] == -1 ? ClpSimplex::atLowerBound :
                               v[k] == -2 ? ClpSimplex::atUpperBound : ClpSimplex::superBasic);
        return 0;
    }
    int Solver::setCBasis(int i, int n, int *v) {
        auto &lp = model->lp();
        if (!lp.statusExists()) lp.createStatus();
        for (int k = 0; k < n; ++k)
            lp.setRowStatus(i+k, v[k] == 0 ? ClpSimplex::basic : lp.rowLower()[i+k] <= -SOLVER_INFINITY ?
                            ClpSimplex::atUpperBound : ClpSimplex::atLowerBound);
        return 0;
    }
}
