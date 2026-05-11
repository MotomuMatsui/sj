/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#ifndef MMSEQS_H
#define MMSEQS_H

#include <string>

// Run MMseqs2 all-vs-all bitscore search via fork/execvp (no shell).
// Writes a tabular result file at `output`.  Returns 0 on success and
// a negative value on failure (with an error message on cerr).
// The MMseqs working temp directory is removed before this function returns.
int mmseqs(std::string const& fst, std::string const& output,
           std::string const& threads, std::string const& sensitivity);

#endif /*MMSEQS_H*/
