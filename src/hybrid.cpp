/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include "hybrid.h"

#include "sc.h"
#include "transitivity.h"
#include "panjep.hpp"

#include <cmath>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#ifdef _OPENMP
#  include <omp.h>
#endif

namespace {

// Below this clade size, recursion stays on the calling thread; spawning an
// OpenMP task would cost more than the work it carries.
constexpr int kTaskCutoff = 64;

// Saturation cap for similarity -> distance conversion.  Pairs with
// similarity == 0 (no detectable homology) become kMaxDist.
constexpr double kMaxDist = 5.0;

// d = -log(sim), clamped to [0, kMaxDist].
inline double sim_to_dist(double sim) {
    if (sim >= 1.0)       return 0.0;
    if (sim <= 1.0e-10)   return kMaxDist;
    double d = -std::log(sim);
    if (d < 0.0)          return 0.0;
    if (d > kMaxDist)     return kMaxDist;
    return d;
}

// Extract W[members, members] as a fresh row-major n*n matrix.
// Each output row is independent → trivially parallel.
double* extract_submatrix(double* const& W, int N,
                          const std::vector<int>& members) {
    int n = static_cast<int>(members.size());
    double* sub = new double[static_cast<std::size_t>(n) * n]();
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) if(n >= 128)
#endif
    for (int i = 0; i < n; ++i) {
        int gi = members[i];
        for (int j = 0; j < n; ++j) {
            sub[i*n + j] = W[gi*N + members[j]];
        }
    }
    return sub;
}

// Strip the trailing ';' from a Newick string returned by panjep::NJSolver.
std::string strip_semicolon(std::string s) {
    if (!s.empty() && s.back() == ';') s.pop_back();
    return s;
}

// Resolve a clade by Neighbor-Joining (panjep).  Leaves are labelled with
// 1-based global IDs (members[i] + 1).
std::string nj_subtree(double* Wsub, int n,
                       const std::vector<int>& members) {
    panjep::NJSolver nj(n);
    for (int i = 0; i < n; ++i)
        nj.set_name(i, std::to_string(members[i] + 1));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            double s = Wsub[i*n + j];
            nj.set_distance(i, j, static_cast<float>(sim_to_dist(s)));
        }
    }
    return strip_semicolon(nj.run());
}

struct Stats { int gs_splits = 0; int nj_subtrees = 0; };

// Thread-safe wrapper for the per-clade progress line.
inline void emit_progress(bool silent, int depth, int n, double t,
                          const char* kind) {
    if (silent) return;
#ifdef _OPENMP
    #pragma omp critical (sj_progress)
#endif
    std::cerr << "  [depth=" << depth
              << " size="    << n
              << " transitivity=" << t << "] -> " << kind << "\n";
}

inline void emit_degenerate(bool silent, int depth, int n) {
    if (silent) return;
#ifdef _OPENMP
    #pragma omp critical (sj_progress)
#endif
    std::cerr << "  [depth=" << depth
              << " size="    << n
              << "] spectral clustering degenerate -> NJ fallback\n";
}

std::string build_subtree(
    double* const& W_full, int N,
    const std::vector<int>& members,
    double threshold, bool silent,
    int depth, Stats& st)
{
    int n = static_cast<int>(members.size());

    if (n == 0) return std::string();
    if (n == 1) return std::to_string(members[0] + 1);
    if (n == 2) {
        // Two-leaf clade: transitivity is undefined; emit a cherry.
        return "(" + std::to_string(members[0]+1) + ","
                   + std::to_string(members[1]+1) + ")";
    }

    // Build the n*n submatrix and measure transitivity on its adjacency graph.
    double* Wsub = extract_submatrix(W_full, N, members);
    double t = transitivity(Wsub, n);

    if (t > threshold) {
        // -------------------- switch to NJ (panjep) ----------------------
        emit_progress(silent, depth, n, t, "NJ (panjep)");
#ifdef _OPENMP
        #pragma omp atomic
#endif
        st.nj_subtrees++;
        std::string nwk = nj_subtree(Wsub, n, members);
        delete[] Wsub;
        return nwk;
    }

    // ----------------------- continue with GS split ----------------------
    emit_progress(silent, depth, n, t, "GS split");

    std::vector<int> res(n, 1);
    std::vector<int> a_local, b_local;
    std::tie(a_local, b_local) = spectral_clustering(Wsub, res, 1);

    // Degenerate cut (one side empty): fall back to NJ on the same Wsub.
    if (a_local.empty() || b_local.empty()) {
        emit_degenerate(silent, depth, n);
#ifdef _OPENMP
        #pragma omp atomic
#endif
        st.nj_subtrees++;
        std::string nwk = nj_subtree(Wsub, n, members);
        delete[] Wsub;
        return nwk;
    }

    delete[] Wsub;
#ifdef _OPENMP
    #pragma omp atomic
#endif
    st.gs_splits++;

    std::vector<int> mem_a, mem_b;
    mem_a.reserve(a_local.size());
    mem_b.reserve(b_local.size());
    for (int i : a_local) mem_a.push_back(members[i]);
    for (int i : b_local) mem_b.push_back(members[i]);

    // Sibling clades are independent → spawn the smaller one as a task,
    // execute the larger one inline.  The `if` clause avoids task overhead
    // for tiny subtrees and serialises panjep at the leaves so its internal
    // OpenMP loops actually parallelise.
    std::string sa, sb;
#ifdef _OPENMP
    const bool a_first = mem_a.size() <= mem_b.size();
    const std::vector<int>& small = a_first ? mem_a : mem_b;
    const std::vector<int>& big   = a_first ? mem_b : mem_a;
    std::string& small_out = a_first ? sa : sb;
    std::string& big_out   = a_first ? sb : sa;

    #pragma omp task default(none) shared(small_out, st, W_full, small, threshold, silent)        firstprivate(N, depth)        if(static_cast<int>(small.size()) >= kTaskCutoff)
    {
        small_out = build_subtree(W_full, N, small, threshold, silent,
                                  depth + 1, st);
    }
    big_out = build_subtree(W_full, N, big, threshold, silent,
                            depth + 1, st);
    #pragma omp taskwait
#else
    sa = build_subtree(W_full, N, mem_a, threshold, silent, depth + 1, st);
    sb = build_subtree(W_full, N, mem_b, threshold, silent, depth + 1, st);
#endif

    return "(" + sa + "," + sb + ")";
}

} // anonymous namespace

std::string hybrid_tree(double* const& W, int N,
                        double threshold, bool silent,
                        int& gs_splits, int& nj_subtrees) {
    std::vector<int> members(N);
    for (int i = 0; i < N; ++i) members[i] = i;

    Stats st;
    std::string body;
#ifdef _OPENMP
    // Allow nested parallelism (one outer level of tasks + one inner level
    // for BLAS / panjep / inner reduction loops).
    omp_set_max_active_levels(2);
    #pragma omp parallel
    {
        #pragma omp single
        body = build_subtree(W, N, members, threshold, silent, 0, st);
    }
#else
    body = build_subtree(W, N, members, threshold, silent, 0, st);
#endif
    gs_splits   = st.gs_splits;
    nj_subtrees = st.nj_subtrees;
    return body + ";";
}
