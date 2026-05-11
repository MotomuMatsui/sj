/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#ifndef BLASTN_H
#define BLASTN_H

#include <string>

// Run NCBI blastn all-vs-all bitscore search via fork/execvp (no shell).
// Writes a 12-column tabular file (BLAST -outfmt 6) at `output`, matching
// the column layout that bl2mat expects from MMseqs2.
//
// The `sensitivity` value follows the same scale as MMseqs2's -s; it is
// mapped to blastn -task as:
//   sensitivity <  3     -> megablast      (close, fast)
//   3 <= sensitivity < 5 -> dc-megablast
//   5 <= sensitivity < 7 -> blastn
//   sensitivity >= 7     -> blastn-short   (most sensitive)
//
// Returns 0 on success, -1 otherwise (with an error message on cerr).
int blastn(std::string const& fst, std::string const& output,
           std::string const& threads, std::string const& sensitivity);

#endif /*BLASTN_H*/
