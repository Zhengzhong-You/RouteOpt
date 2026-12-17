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
#include <algorithm>
#include <cstddef>

namespace RouteOpt {
    inline bool allFiniteBounds(int n, const double *lo, const double *hi, double inf, const char *types = nullptr) {
        const double limit = std::min(inf, SOLVER_INFINITY);
        for (int j = 0; j < n; ++j) {
            if (types && types[j] == SOLVER_BINARY) continue;
            if (lo[j] <= -limit || hi[j] >= limit) return false;
        }
        return true;
    }

    inline void insertionSortPairs(int *ind, double *val, size_t len) {
        for (size_t i = 1; i < len; ++i) {
            const int key = ind[i];
            const double v = val[i];
            size_t j = i;
            while (j > 0 && ind[j - 1] > key) {
                ind[j] = ind[j - 1];
                val[j] = val[j - 1];
                --j;
            }
            ind[j] = key;
            val[j] = v;
        }
    }

    inline void siftDownPairs(int *ind, double *val, size_t root, size_t end) {
        const int key = ind[root];
        const double v = val[root];
        while (true) {
            size_t child = 2 * root + 1;
            if (child >= end) break;
            if (child + 1 < end && ind[child] < ind[child + 1]) ++child;
            if (key >= ind[child]) break;
            ind[root] = ind[child];
            val[root] = val[child];
            root = child;
        }
        ind[root] = key;
        val[root] = v;
    }

    inline void heapSortPairs(int *ind, double *val, size_t len) {
        if (len < 2) return;
        for (size_t i = len / 2; i-- > 0;) siftDownPairs(ind, val, i, len);
        for (size_t end = len - 1; end > 0; --end) {
            std::swap(ind[0], ind[end]);
            std::swap(val[0], val[end]);
            siftDownPairs(ind, val, 0, end);
        }
    }

    inline void introSortPairs(int *ind, double *val, size_t len, int depthLimit) {
        while (len > 32) {
            if (depthLimit == 0) {
                heapSortPairs(ind, val, len);
                return;
            }
            --depthLimit;
            const size_t mid = len / 2;
            const size_t last = len - 1;
            if (ind[mid] < ind[0]) { std::swap(ind[mid], ind[0]); std::swap(val[mid], val[0]); }
            if (ind[last] < ind[0]) { std::swap(ind[last], ind[0]); std::swap(val[last], val[0]); }
            if (ind[last] < ind[mid]) { std::swap(ind[last], ind[mid]); std::swap(val[last], val[mid]); }
            const int pivot = ind[mid];
            size_t i = 0, j = last;
            while (true) {
                while (ind[i] < pivot) ++i;
                while (ind[j] > pivot) --j;
                if (i >= j) break;
                std::swap(ind[i], ind[j]);
                std::swap(val[i], val[j]);
                ++i;
                --j;
            }
            const size_t leftLen = j + 1;
            const size_t rightLen = len - leftLen;
            if (leftLen < rightLen) {
                introSortPairs(ind, val, leftLen, depthLimit);
                ind += leftLen;
                val += leftLen;
                len = rightLen;
            } else {
                introSortPairs(ind + leftLen, val + leftLen, rightLen, depthLimit);
                len = leftLen;
            }
        }
        insertionSortPairs(ind, val, len);
    }

    template<class Offset>
    inline void sortSparseEntries(int n, const Offset *beg, Offset nz, int *ind, double *val) {
        if (!beg || !ind || !val || n <= 0 || nz <= 1) return;
        for (int r = 0; r < n; ++r) {
            const Offset start = beg[r];
            const Offset end = r + 1 < n ? beg[r + 1] : nz;
            if (end <= start || end - start <= 1) continue;
            bool sorted = true;
            for (Offset k = start + 1; k < end; ++k) {
                if (ind[k - 1] > ind[k]) { sorted = false; break; }
            }
            if (sorted) continue;
            const size_t len = static_cast<size_t>(end - start);
            int depthLimit = 0;
            for (size_t m = len; m > 1; m >>= 1) depthLimit += 2;
            introSortPairs(ind + start, val + start, len, depthLimit);
        }
    }
}
