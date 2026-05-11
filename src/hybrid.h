/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#ifndef HYBRID_H
#define HYBRID_H

#include <string>

// Build a hybrid GS+NJ tree from a sequence-similarity matrix.
//
//   W           - row-major N x N similarity matrix, values in [0, 1]
//   N           - number of sequences (>= 2)
//   threshold   - transitivity threshold; switch to NJ when t > threshold
//   silent      - if true, suppress progress messages on stderr
//   gs_splits   - (out) number of GS spectral splits performed
//   nj_subtrees - (out) number of NJ-resolved subtrees produced
//
// Returns a Newick string terminated with ';' .  Leaves are labelled by
// 1-based integer IDs matching the order in the FASTA annotation file.
std::string hybrid_tree(double* const& W, int N,
                        double threshold, bool silent,
                        int& gs_splits, int& nj_subtrees);

#endif /* HYBRID_H */
