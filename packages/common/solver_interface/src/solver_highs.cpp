// RouteOpt - GPL-3.0
#include "native.hpp"
#include <Highs.h>
#include <memory>
#include <optional>
#include <type_traits>

namespace RouteOpt {
    static_assert(std::is_same_v<HighsInt, int>, "RouteOpt needs a 32-bit-index HiGHS build");

    struct SOLVERenv { std::string log; };

    struct SOLVERmodel {
        SOLVERmodel() { highs.setOptionValue("output_flag", false); }
        Highs highs;
        const HighsLp &lp() const { return highs.getLp(); }

        // HiGHS represents binary as integer with clipped bounds. Preserve the
        // original bounds when a restricted master is relaxed back to an LP.
        struct Bounds { double lower, upper; };
        std::vector<std::optional<Bounds>> binary;
    };

    inline int check(HighsStatus result) { return result == HighsStatus::kError ? -1 : 0; }

    namespace {
        bool valid(int start, int len, int size) {
            return start >= 0 && len >= 0 && start <= size && len <= size - start;
        }

        int slice(const std::vector<double> &data, int first, int len, double *out) {
            if (!valid(first, len, data.size())) return -1;
            std::copy_n(data.begin() + first, len, out);
            return 0;
        }

        char sense(const HighsLp &lp, int i) {
            if (lp.row_lower_[i] == lp.row_upper_[i]) return SOLVER_EQUAL;
            if (lp.row_lower_[i] == -kHighsInf) return SOLVER_LESS_EQUAL;
            if (lp.row_upper_[i] == kHighsInf) return SOLVER_GREATER_EQUAL;
            return 0; // A ranged row has no single RouteOpt sense.
        }

        int highsRowBounds(int n, const char *senses, const double *rhs,
                      std::vector<double> &lower, std::vector<double> &upper) {
            for (int i = 0; i < n; ++i) {
                const char s = senses[i];
                if (s != SOLVER_EQUAL && s != SOLVER_LESS_EQUAL && s != SOLVER_GREATER_EQUAL) return -1;
                lower[i] = s == SOLVER_LESS_EQUAL ? -kHighsInf : rhs[i];
                upper[i] = s == SOLVER_GREATER_EQUAL ? kHighsInf : rhs[i];
            }
            return 0;
        }

    }

    int Solver::loadEnv(const char *log) { env = new SOLVERenv{log ? log : ""}; return 0; }
    void Solver::freeEnv() { delete env; env = nullptr; }

    int Solver::newModel(const char *name, int n, double *obj, double *lb, double *ub,
                         char *types, char **names) {
        model = new SOLVERmodel;
        options = defaults;
        settingsChanged = true;
        available = false;
        if (name) ROUTEOPT_CHECK(check(model->highs.passModelName(name)));
        return addVars(n, 0, nullptr, nullptr, nullptr, obj, lb, ub, types, names);
    }

    int Solver::freeModel() {
        delete model;
        model = nullptr;
        return 0;
    }

    SOLVERmodel *Solver::copyModel() const {
        auto copy = std::make_unique<SOLVERmodel>();
        copy->binary = model->binary;
        const auto &basis = model->highs.getBasis();
        if (check(copy->highs.passModel(model->highs.getModel())) ||
            (basis.valid && check(copy->highs.setBasis(basis))))
            throw std::runtime_error("Cannot copy solver model");
        return copy.release();
    }

    int Solver::readModel(const char *file) {
        auto loaded = std::make_unique<SOLVERmodel>();
        ROUTEOPT_CHECK(check(loaded->highs.readModel(file)));
        if (loaded->highs.getModel().hessian_.dim_) return -1;
        for (auto type : loaded->lp().integrality_)
            if (type != HighsVarType::kContinuous && type != HighsVarType::kInteger) return -1;
        options = defaults;
        settingsChanged = true;
        available = false;
        model = loaded.release();
        return 0;
    }

    int Solver::write(const char *file) const { return check(model->highs.writeModel(file)); }
    int Solver::getNumRow(int *v) const { *v = model->lp().num_row_; return 0; }
    int Solver::getNumCol(int *v) const { *v = model->lp().num_col_; return 0; }

    int Solver::addConstraints(int n, int nz, int *beg, int *ind, double *val,
                               char *senses, double *rhs, char **names) {
        if (n < 0 || nz < 0 || (n && (!senses || !rhs))) return -1;
        if (!n) return 0;
        std::vector<double> lower(n), upper(n);
        ROUTEOPT_CHECK(highsRowBounds(n, senses, rhs, lower, upper));
        int first = model->lp().num_row_;
        available = false;
        ROUTEOPT_CHECK(check(model->highs.addRows(n, lower.data(), upper.data(), nz, beg, ind, val)));
        if (names) for (int i = 0; i < n; ++i)
            if (names[i]) ROUTEOPT_CHECK(check(model->highs.passRowName(first+i, names[i])));
        return 0;
    }

    int Solver::addVars(int n, int nz, int *beg, int *ind, double *val, double *obj,
                        double *lb, double *ub, char *types, char **names) {
        if (n < 0 || nz < 0) return -1;
        if (!n) return 0;
        std::vector<double> zeros, infinity;
        if (!obj || !lb) zeros.resize(n);
        if (!ub) {
            infinity.assign(n, kHighsInf);
            if (types) for (int i = 0; i < n; ++i)
                if (types[i] == SOLVER_BINARY) infinity[i] = 1;
        }
        int first = model->lp().num_col_;
        available = false;
        ROUTEOPT_CHECK(check(model->highs.addCols(n, obj ? obj : zeros.data(), lb ? lb : zeros.data(),
                                                  ub ? ub : infinity.data(), nz, beg, ind, val)));
        if (names) for (int i = 0; i < n; ++i)
            if (names[i]) ROUTEOPT_CHECK(check(model->highs.passColName(first+i, names[i])));
        if (!model->binary.empty()) model->binary.resize(first+n);
        return types ? setVTypeArray(first, n, types) : 0;
    }

    int Solver::setVTypeArray(int first, int n, char *types) {
        const auto &lp = model->lp();
        if (!valid(first, n, lp.num_col_)) return -1;
        if (!n) return 0;
        std::vector<HighsVarType> kind(n);
        for (int i = 0; i < n; ++i) {
            if (types[i] == SOLVER_CONTINUOUS) kind[i] = HighsVarType::kContinuous;
            else if (types[i] == SOLVER_INTEGER || types[i] == SOLVER_BINARY) kind[i] = HighsVarType::kInteger;
            else return -1;
        }
        available = false;
        auto &binary = model->binary;
        if (!binary.empty() || std::find(types, types+n, SOLVER_BINARY) != types+n) {
            binary.resize(lp.num_col_);
            std::vector<double> lower(n), upper(n);
            for (int i = 0; i < n; ++i) {
                int j = first+i;
                auto raw = binary[j].value_or(SOLVERmodel::Bounds{lp.col_lower_[j], lp.col_upper_[j]});
                lower[i] = raw.lower;
                upper[i] = raw.upper;
                if (types[i] == SOLVER_BINARY) {
                    binary[j] = raw;
                    lower[i] = std::max(0., raw.lower);
                    upper[i] = std::min(1., raw.upper);
                } else binary[j].reset();
            }
            ROUTEOPT_CHECK(check(model->highs.changeColsBounds(first, first+n-1, lower.data(), upper.data())));
        }
        return check(model->highs.changeColsIntegrality(first, first+n-1, kind.data()));
    }

    int Solver::delConstraints(int n, int *indices) {
        available = false;
        return n ? check(model->highs.deleteRows(n, indices)) : 0;
    }

    int Solver::delVars(int n, int *indices) {
        available = false;
        if (!n) return 0;
        auto &binary = model->binary;
        if (binary.empty()) return check(model->highs.deleteCols(n, indices));
        std::vector<int> mask(binary.size());
        for (int k = 0; k < n; ++k) {
            if (!valid(indices[k], 1, mask.size())) return -1;
            mask[indices[k]] = 1;
        }
        ROUTEOPT_CHECK(check(model->highs.deleteCols(mask.data())));
        for (size_t j = 0; j < mask.size(); ++j)
            if (mask[j] >= 0) binary[mask[j]] = binary[j];
        binary.resize(model->lp().num_col_);
        return 0;
    }

    int Solver::getConstraints(int *nz, int *beg, int *ind, double *val, int start, int len) const {
        int n;
        if (!len) { *nz = 0; return 0; }
        return check(model->highs.getRows(start, start+len-1, n, nullptr, nullptr, *nz, beg, ind, val));
    }

    int Solver::getVars(int *nz, int *beg, int *ind, double *val, int start, int len) const {
        int n;
        if (!len) { *nz = 0; return 0; }
        return check(model->highs.getCols(start, start+len-1, n, nullptr, nullptr, nullptr, *nz, beg, ind, val));
    }

    int Solver::getCoeff(int row, int col, double &v) const {
        return check(model->highs.getCoeff(row, col, v));
    }

    int Solver::changeCoeffs(int n, int *rows, int *cols, double *val) {
        available = false;
        for (int i = 0; i < n; ++i)
            ROUTEOPT_CHECK(check(model->highs.changeCoeff(rows[i], cols[i], val[i])));
        return 0;
    }

    int Solver::getSense(int first, int len, char *out) {
        if (!valid(first, len, model->lp().num_row_)) return -1;
        for (int i = 0; i < len; ++i) {
            out[i] = sense(model->lp(), first+i);
            if (!out[i]) return -1;
        }
        return 0;
    }

    int Solver::getRhs(int first, int len, double *out) const {
        const auto &lp = model->lp();
        if (!valid(first, len, lp.num_row_)) return -1;
        for (int i = first; i < first+len; ++i) {
            if (!sense(lp, i)) return -1;
            out[i-first] = sense(lp, i) == SOLVER_GREATER_EQUAL ? lp.row_lower_[i] : lp.row_upper_[i];
        }
        return 0;
    }

    int Solver::setRhs(int first, int len, char *senses, double *rhs) {
        if (!valid(first, len, model->lp().num_row_)) return -1;
        if (!len) return 0;
        std::vector<double> lo(len), hi(len);
        ROUTEOPT_CHECK(highsRowBounds(len, senses, rhs, lo, hi));
        available = false;
        return check(model->highs.changeRowsBounds(first, first+len-1, lo.data(), hi.data()));
    }

    int Solver::getObj(int first, int len, double *v) const {
        return slice(model->lp().col_cost_, first, len, v);
    }

    int Solver::changeObj(int first, int len, double *v) {
        available = false;
        return len ? check(model->highs.changeColsCost(first, first+len-1, v)) : 0;
    }

    int Solver::setModelSense(int v) {
        if (v != SOLVER_MIN_SENSE && v != SOLVER_MAX_SENSE) return -1;
        available = false;
        return check(model->highs.changeObjectiveSense(static_cast<ObjSense>(v)));
    }

    int Solver::setColLower(int i, double v) {
        if (!valid(i, 1, model->lp().num_col_)) return -1;
        available = false;
        if (!model->binary.empty() && model->binary[i]) {
            model->binary[i]->lower = v;
            v = std::max(0., v);
        }
        return check(model->highs.changeColBounds(i, v, model->lp().col_upper_[i]));
    }

    int Solver::setColUpper(int i, double v) {
        if (!valid(i, 1, model->lp().num_col_)) return -1;
        available = false;
        if (!model->binary.empty() && model->binary[i]) {
            model->binary[i]->upper = v;
            v = std::min(1., v);
        }
        return check(model->highs.changeColBounds(i, model->lp().col_lower_[i], v));
    }

    int Solver::getColLower(int i, double *v) const {
        ROUTEOPT_CHECK(slice(model->lp().col_lower_, i, 1, v));
        if (!model->binary.empty() && model->binary[i]) *v = model->binary[i]->lower;
        if (*v == -kHighsInf) *v = -SOLVER_INFINITY;
        return 0;
    }

    int Solver::getColUpper(int i, double *v) const {
        ROUTEOPT_CHECK(slice(model->lp().col_upper_, i, 1, v));
        if (!model->binary.empty() && model->binary[i]) *v = model->binary[i]->upper;
        if (*v == kHighsInf) *v = SOLVER_INFINITY;
        return 0;
    }

    int Solver::solve(int method) const {
        auto &highs = model->highs;
        bool mip = model->lp().isMip();
        auto set = [&](const char *key, auto v) { return check(highs.setOptionValue(key, v)); };
        if (settingsChanged || lastMethod != (mip ? MIP_METHOD : method)) {
            ROUTEOPT_CHECK(set("output_flag", options.output != 0));
            if (!env->log.empty()) ROUTEOPT_CHECK(set("log_file", env->log));
            ROUTEOPT_CHECK(set("threads", options.threads));
            ROUTEOPT_CHECK(set("time_limit", options.seconds));
            ROUTEOPT_CHECK(set("primal_feasibility_tolerance", options.feasibility));
            ROUTEOPT_CHECK(set("mip_feasibility_tolerance", options.integrality));
            ROUTEOPT_CHECK(set("mip_rel_gap", options.gap));
            ROUTEOPT_CHECK(set("allow_unbounded_or_infeasible", !options.rays));
            // Explicitly choosing simplex or IPM would solve the LP relaxation of a MIP.
            ROUTEOPT_CHECK(set("solver", mip ? "choose" : method == SOLVER_BARRIER ? "ipm" : "simplex"));
            ROUTEOPT_CHECK(set("simplex_strategy", method == SOLVER_PRIMAL_SIMPLEX ? 4 : 1));
            ROUTEOPT_CHECK(set("run_crossover", options.crossover == SOLVER_CROSSOVER_DOWN ? "off" : "on"));
            settingsChanged = false;
            lastMethod = mip ? MIP_METHOD : method;
        }
        ROUTEOPT_CHECK(check(highs.run()));
        // Without crossover, IPM can stop with an imprecise solution on a branch LP.
        if (!mip && method == SOLVER_BARRIER && highs.getModelStatus() == HighsModelStatus::kUnknown) {
            settingsChanged = true;
            ROUTEOPT_CHECK(set("solver", "simplex"));
            ROUTEOPT_CHECK(check(highs.run()));
        }
        switch (highs.getModelStatus()) {
            case HighsModelStatus::kOptimal: status = SOLVER_OPTIMAL; break;
            case HighsModelStatus::kInfeasible: status = SOLVER_MIP_INFEASIBLE; break;
            case HighsModelStatus::kUnbounded: status = SOLVER_UNBOUNDED; break;
            case HighsModelStatus::kUnboundedOrInfeasible: status = SOLVER_INF_OR_UNBD; break;
            case HighsModelStatus::kTimeLimit: status = SOLVER_TIME_LIMIT; break;
            case HighsModelStatus::kObjectiveBound: status = SOLVER_CUTOFF; break;
            case HighsModelStatus::kUnknown: status = SOLVER_NUMERIC; break;
            default: status = SOLVER_INTERRUPTED;
        }
        if (highs.getInfo().primal_solution_status == kSolutionStatusFeasible) {
            available = highs.getSolution().value_valid;
            if (options.cutoff != SOLVER_INFINITY &&
                (highs.getObjectiveValue() - options.cutoff) * static_cast<int>(model->lp().sense_) > 0) {
                available = false;
                if (status == SOLVER_OPTIMAL) status = SOLVER_CUTOFF;
            }
        }
        if (status == SOLVER_OPTIMAL && (!available || (!mip && !highs.getSolution().dual_valid))) return -1;
        return 0;
    }

    int Solver::getObjVal(double *v) const {
        if (!available) return -1;
        *v = model->highs.getObjectiveValue();
        return 0;
    }

    int Solver::getX(int i, int n, double *v) const {
        return available ? slice(model->highs.getSolution().col_value, i, n, v) : -1;
    }

    int Solver::getDual(int i, int n, double *v) const {
        return available && model->highs.getSolution().dual_valid ? slice(model->highs.getSolution().row_dual, i, n, v) : -1;
    }

    int Solver::getRC(int i, int n, double *v) const {
        return available && model->highs.getSolution().dual_valid ? slice(model->highs.getSolution().col_dual, i, n, v) : -1;
    }

    int Solver::getSlack(int first, int n, double *v) const {
        if (!available) return -1;
        ROUTEOPT_CHECK(getRhs(first, n, v));
        for (int i = 0; i < n; ++i) v[i] -= model->highs.getSolution().row_value[first+i];
        return 0;
    }

    namespace {
        using Basis = HighsBasisStatus;
        int readBasis(const HighsBasis &basis, bool cols, int first, int n, int *out) {
            const auto &data = cols ? basis.col_status : basis.row_status;
            if (!basis.valid || !valid(first, n, data.size())) return -1;
            for (int i = 0; i < n; ++i) {
                auto b = data[first+i];
                out[i] = b == Basis::kBasic ? 0 : !cols || b == Basis::kLower ? -1 :
                         b == Basis::kUpper ? -2 : -3;
            }
            return 0;
        }

        int writeBasis(Highs &h, bool cols, int first, int n, const int *values) {
            auto basis = h.getBasis();
            const auto &lp = h.getLp();
            if (!basis.valid) {
                basis.col_status.assign(lp.num_col_, Basis::kLower);
                basis.row_status.assign(lp.num_row_, Basis::kBasic);
            }
            auto &data = cols ? basis.col_status : basis.row_status;
            if (!valid(first, n, data.size())) return -1;
            for (int i = 0; i < n; ++i) {
                int v = values[i], j = first+i;
                if (v > 0 || v < (cols ? -3 : -1)) return -1;
                if (!cols && v == -1 && lp.row_lower_[j] == -kHighsInf) v = -2;
                data[j] = v == 0 ? Basis::kBasic : v == -1 ? Basis::kLower :
                          v == -2 ? Basis::kUpper : Basis::kZero;
            }
            return check(h.setBasis(basis));
        }
    }

    int Solver::getVBasis(int i, int n, int *v) const { return readBasis(model->highs.getBasis(), true, i, n, v); }
    int Solver::getCBasis(int i, int n, int *v) const { return readBasis(model->highs.getBasis(), false, i, n, v); }
    int Solver::setVBasis(int i, int n, int *v) { return writeBasis(model->highs, true, i, n, v); }
    int Solver::setCBasis(int i, int n, int *v) { return writeBasis(model->highs, false, i, n, v); }

}
