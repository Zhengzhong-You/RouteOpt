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
}
