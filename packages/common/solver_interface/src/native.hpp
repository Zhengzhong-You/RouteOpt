/*
 * Copyright (c) 2025 Zhengzhong (Ricky) You.
 * All rights reserved.
 * Software: RouteOpt
 * License: GPL-3.0
 */

#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#endif
#include "solver.hpp"
#include "sparse_sort.hpp"
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <vector>

#define ROUTEOPT_CHECK(call) do { int error_ = (call); if (error_) return error_; } while (false)

namespace RouteOpt {
    inline std::vector<int> indices(int first, int n) {
        std::vector<int> ids(n);
        std::iota(ids.begin(), ids.end(), first);
        return ids;
    }

    inline std::vector<int> offsets(int n, int nz, const int *beg) {
        std::vector<int> starts(n+1, 0);
        if (nz) std::copy_n(beg, n, starts.begin());
        starts[n] = nz;
        return starts;
    }

    inline std::vector<double> bounds(int n, const double *values, double fallback, double infinity) {
        std::vector<double> result(n, fallback);
        if (values) for (int i = 0; i < n; ++i) result[i] = std::clamp(values[i], -infinity, infinity);
        return result;
    }

    inline void rowBounds(int n, const char *sense, const double *rhs, double inf,
                          std::vector<double> &lo, std::vector<double> &hi) {
        for (int i = 0; i < n; ++i) {
            lo[i] = sense[i] == SOLVER_LESS_EQUAL ? -inf : rhs[i];
            hi[i] = sense[i] == SOLVER_GREATER_EQUAL ? inf : rhs[i];
        }
    }

    inline int rowData(int n, const double *lo, const double *hi, double inf, char *s, double *rhs) {
        for (int i = 0; i < n; ++i) {
            if (lo[i] != hi[i] && lo[i] > -inf && hi[i] < inf) return -1;
            if (s) s[i] = lo[i] == hi[i] ? SOLVER_EQUAL : lo[i] <= -inf ? SOLVER_LESS_EQUAL : SOLVER_GREATER_EQUAL;
            if (rhs) rhs[i] = hi[i] >= inf ? lo[i] : hi[i];
        }
        return 0;
    }
}

namespace RouteOpt {
    // CPLEX, COPT and SCIP LPI encode lower/basic/upper/free as 0/1/2/3.
    inline int readBasis(const std::vector<int> &data, bool cols, int first, int n, int *out) {
        if (first < 0 || n < 0 || size_t(first)+n > data.size()) return -1;
        for (int i = 0; i < n; ++i) {
            int b = data[first+i];
            out[i] = b == 1 ? 0 : !cols || b == 0 || b == 4 ? -1 : b == 2 ? -2 : -3;
        }
        return 0;
    }

    inline int writeBasis(std::vector<int> &data, bool cols, int first, int n, const int *values) {
        if (first < 0 || n < 0 || size_t(first)+n > data.size()) return -1;
        for (int i = 0; i < n; ++i) {
            int v = values[i];
            if (v > 0 || v < (cols ? -3 : -1)) return -1;
            data[first+i] = v == 0 ? 1 : v == -1 ? 0 : v == -2 ? 2 : 3;
        }
        return 0;
    }

    // Apply a batch of matrix coefficient updates in O(nnz + n log(n/nc)) by rebuilding
    // column-major CSC storage in one pass (last-write-wins on duplicate (row, col),
    // exact 0.0 entries removed, row indices sorted per column). Avoids O(n * nnz)
    // element shifts in solvers without a native bulk coefficient update API.
    template<class InOffset, class OutOffset>
    inline bool rebuildCscWithUpdates(
        int nr, int nc,
        const InOffset *oldStarts, const int *oldLens,
        const int *oldInds, const double *oldVals,
        int n, const int *rows, const int *cols, const double *vals,
        std::vector<OutOffset> &newStarts,
        std::vector<int> &newInds,
        std::vector<double> &newVals) {
        if (nr < 0 || nc < 0 || n < 0) return false;
        std::vector<int> colCount(nc, 0);
        for (int k = 0; k < n; ++k) {
            if (rows[k] < 0 || rows[k] >= nr || cols[k] < 0 || cols[k] >= nc) return false;
            ++colCount[cols[k]];
        }
        std::vector<int> colOff(nc + 1, 0);
        for (int j = 0; j < nc; ++j) colOff[j + 1] = colOff[j] + colCount[j];
        std::vector<int> order(n);
        std::vector<int> cursor = colOff;
        for (int k = 0; k < n; ++k) order[cursor[cols[k]]++] = k;

        size_t estNnz = 0;
        if (nc > 0) {
            if (oldLens) {
                for (int j = 0; j < nc; ++j) estNnz += static_cast<size_t>(oldLens[j]);
            } else {
                estNnz = static_cast<size_t>(oldStarts[nc]);
            }
        }
        newStarts.assign(nc + 1, OutOffset{0});
        newInds.clear();
        newVals.clear();
        newInds.reserve(estNnz + static_cast<size_t>(n / 4));
        newVals.reserve(estNnz + static_cast<size_t>(n / 4));

        std::vector<std::pair<int, double>> upd, oldCol;
        for (int j = 0; j < nc; ++j) {
            newStarts[j] = static_cast<OutOffset>(newInds.size());
            const size_t ob = static_cast<size_t>(oldStarts[j]);
            const size_t oe = oldLens ? (ob + static_cast<size_t>(oldLens[j])) : static_cast<size_t>(oldStarts[j + 1]);
            const int b = colOff[j], e = colOff[j + 1];
            if (b == e) {
                if (oe > ob) {
                    newInds.insert(newInds.end(), oldInds + ob, oldInds + oe);
                    newVals.insert(newVals.end(), oldVals + ob, oldVals + oe);
                }
                continue;
            }
            upd.clear();
            upd.reserve(static_cast<size_t>(e - b));
            for (int p = b; p < e; ++p) {
                const int k = order[p];
                upd.emplace_back(rows[k], vals[k]);
            }
            std::stable_sort(upd.begin(), upd.end(),
                             [](const auto &a, const auto &c) { return a.first < c.first; });
            size_t w = 0;
            for (size_t r = 0; r < upd.size(); ++r) {
                if (r + 1 < upd.size() && upd[r].first == upd[r + 1].first) continue;
                upd[w++] = upd[r];
            }
            upd.resize(w);

            bool oldSorted = true;
            for (size_t p = ob + 1; p < oe; ++p) {
                if (oldInds[p - 1] > oldInds[p]) { oldSorted = false; break; }
            }
            if (!oldSorted) {
                oldCol.clear();
                oldCol.reserve(oe - ob);
                for (size_t p = ob; p < oe; ++p) oldCol.emplace_back(oldInds[p], oldVals[p]);
                std::sort(oldCol.begin(), oldCol.end(),
                          [](const auto &a, const auto &c) { return a.first < c.first; });
            }
            const size_t on = oe - ob;
            auto oldRow = [&](size_t idx) { return oldSorted ? oldInds[ob + idx] : oldCol[idx].first; };
            auto oldVal = [&](size_t idx) { return oldSorted ? oldVals[ob + idx] : oldCol[idx].second; };
            size_t oi = 0, ui = 0;
            while (oi < on && ui < upd.size()) {
                const int rOld = oldRow(oi), rUpd = upd[ui].first;
                if (rOld < rUpd) {
                    newInds.push_back(rOld);
                    newVals.push_back(oldVal(oi));
                    ++oi;
                } else if (rUpd < rOld) {
                    if (upd[ui].second != 0.0) {
                        newInds.push_back(rUpd);
                        newVals.push_back(upd[ui].second);
                    }
                    ++ui;
                } else {
                    if (upd[ui].second != 0.0) {
                        newInds.push_back(rUpd);
                        newVals.push_back(upd[ui].second);
                    }
                    ++oi;
                    ++ui;
                }
            }
            while (oi < on) {
                newInds.push_back(oldRow(oi));
                newVals.push_back(oldVal(oi));
                ++oi;
            }
            while (ui < upd.size()) {
                if (upd[ui].second != 0.0) {
                    newInds.push_back(upd[ui].first);
                    newVals.push_back(upd[ui].second);
                }
                ++ui;
            }
        }
        newStarts[nc] = static_cast<OutOffset>(newInds.size());
        return true;
    }
}
