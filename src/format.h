/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#ifndef FORMAT_H
#define FORMAT_H

#include <fstream>
#include <string>

int  readFASTA(std::ifstream& ifs, std::ofstream& ofs1, std::ofstream& ofs2, int& row);
int  bl2mat   (std::ifstream& ifs, double*& W, int const& size);
void addLABEL (std::string const& newick, std::string& newick_ann,
               std::string const& annotation_txt, int const& size);

// Auto-detect: returns true if >= 90% of the (sampled, non-gap) residues
// in `path` are nucleotide letters (ACGTUN + IUPAC ambiguities).  Scans
// at most ~50 KB of sequence content before deciding.
bool is_nucleotide_fasta(std::string const& path);

#endif /*FORMAT_H*/
