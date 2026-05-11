/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include <iostream>
#include <string>

#include "messages.h"

using namespace std;

void print_banner() {
    string banner =
        "------------------------------------------\n"
        "  sj v0.1  (Graph Splitting + NJ)         \n"
        "                                          \n"
        "    based on:                             \n"
        "      gs     - Matsui & Iwasaki (2019)    \n"
        "      panjep - Matsui (2026)              \n"
        "                                          \n"
        "    hybrid switching on transitivity      \n"
        "------------------------------------------\n";
    cerr << banner << endl;
}

void print_usage(char*& program) {
    cerr <<
        "Usage: " << program << " [options] <input.fasta>\n"
        "\n"
        "  -T FLOAT  transitivity threshold; clades with t > T are resolved\n"
        "            by NJ (panjep) instead of GS spectral clustering.\n"
        "            range (0, 1].  default: 0.68\n"
        "  -t INT    threads (drives both the search engine and internal\n"
        "            OpenMP parallelism).  default: 1\n"
        "  -m FLOAT  search sensitivity [1, 7.5].  default: 7.5\n"
        "            - protein input  -> MMseqs2 -s\n"
        "            - nucleotide input -> blastn -task\n"
        "                <3: megablast, <5: dc-megablast,\n"
        "                <7: blastn,   >=7: blastn-short\n"
        "  -l        label leaves with original FASTA names (not numeric IDs)\n"
        "  -s        silent mode (suppress per-clade progress on stderr)\n"
        "  -h        show this help\n"
        "  -v        show version banner and exit\n"
        "\n"
        "Alphabet is auto-detected (>=90% nucleotide chars -> nucleotide mode).\n"
        "Required runtime dependencies:\n"
        "  - MMseqs2     for protein input    (brew install mmseqs2)\n"
        "  - NCBI BLAST+ for nucleotide input (brew install blast)\n"
        "\n"
        "Output: a Newick tree printed to stdout.  In GS portions the tree\n"
        "has no branch lengths; NJ-resolved sub-trees carry branch lengths\n"
        "estimated by panjep from d = -log(similarity).\n"
        << endl;
}
