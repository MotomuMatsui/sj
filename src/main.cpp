/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include <fstream>
#include <iostream>
#include <regex>
#include <string>
#include <unistd.h>

#include "blastn.h"
#include "format.h"
#include "hybrid.h"
#include "messages.h"
#include "mmseqs.h"
#include "transitivity.h"

#ifdef _OPENMP
#  include <omp.h>
#endif

using namespace std;

int main(int argc, char* argv[]) {

    // ----- Options --------------------------------------------------------
    int    silence     = 0;        // -s
    int    label       = 0;        // -l
    double threshold   = 0.68;     // -T
    string threads     = "1";      // -t
    string sensitivity = "7.5";    // -m

    opterr = 0;
    int opt;
    regex re_num(R"(^[\d\.]+$)");

    while ((opt = getopt(argc, argv, "slhvT:t:m:")) != -1) {
        if (opt == 'T') {
            if (regex_match(optarg, re_num)) {
                double v = atof(optarg);
                if (v > 0.0 && v <= 1.0) {
                    threshold = v;
                } else {
                    print_banner();
                    cerr << "Option -T must be in (0, 1].\n" << endl;
                    print_usage(argv[0]);
                    return -1;
                }
            } else {
                print_banner();
                cerr << "Option -T requires a floating-point argument.\n" << endl;
                print_usage(argv[0]);
                return -1;
            }
        } else if (opt == 't') {
            if (regex_match(optarg, re_num) && atoi(optarg) > 0) {
                threads = string(optarg);
            } else {
                print_banner();
                cerr << "Option -t requires a positive integer.\n" << endl;
                print_usage(argv[0]);
                return -1;
            }
        } else if (opt == 'm') {
            if (regex_match(optarg, re_num)) {
                double v = atof(optarg);
                if (v >= 1.0 && v <= 7.5) {
                    sensitivity = string(optarg);
                } else {
                    print_banner();
                    cerr << "Option -m must be in [1, 7.5].\n" << endl;
                    print_usage(argv[0]);
                    return -1;
                }
            } else {
                print_banner();
                cerr << "Option -m requires a floating-point argument.\n" << endl;
                print_usage(argv[0]);
                return -1;
            }
        } else if (opt == 's') {
            silence = 1;
        } else if (opt == 'l') {
            label = 1;
        } else if (opt == 'h') {
            print_banner();
            print_usage(argv[0]);
            return 0;
        } else if (opt == 'v') {
            print_banner();
            return 0;
        } else {  // '?'
            print_banner();
            cerr << "Invalid option.\n" << endl;
            print_usage(argv[0]);
            return -1;
        }
    }

    // ----- Positional input file -----------------------------------------
    if (optind >= argc) {
        print_banner();
        cerr << argv[0] << " requires an input FASTA file.\n" << endl;
        print_usage(argv[0]);
        return -1;
    }
    string input = argv[optind];

    // Wire -t to OpenMP as well so a single flag controls both MMseqs
    // and in-process parallelism.  OMP_NUM_THREADS in the environment
    // still overrides this if the user sets it explicitly beforehand.
#ifdef _OPENMP
    {
        int nt = atoi(threads.c_str());
        if (nt > 0) omp_set_num_threads(nt);
    }
#endif

    // ----- Derive working file names -------------------------------------
    // If the input has an extension, replace it; otherwise append the suffix
    // so that the three derived paths stay distinct.
    regex re_ext(R"(\.[^\.]+$)");
    auto original_fasta = string(input);
    auto derive = [&](char const* suffix) {
        return regex_search(original_fasta, re_ext)
                 ? regex_replace(original_fasta, re_ext, suffix)
                 : original_fasta + suffix;
    };
    auto annotation_txt = derive("_annotation.txt");
    auto simple_fasta   = derive("_simple.fst");
    auto search_result  = derive("_search.txt");

    ifstream ifs1(original_fasta);
    ofstream ofs1(annotation_txt);
    ofstream ofs2(simple_fasta);

    if (ifs1.fail()) {
        cerr << "\nCannot open " << original_fasta << "!" << endl; return -1;
    }
    if (ofs1.fail()) {
        cerr << "\nCannot create " << annotation_txt << "!" << endl; return -1;
    }
    if (ofs2.fail()) {
        cerr << "\nCannot create " << simple_fasta   << "!" << endl; return -1;
    }

    // ----- Parse FASTA ----------------------------------------------------
    int size = 0;
    auto file_condition = readFASTA(ifs1, ofs1, ofs2, size);
    ofs1.close();
    ofs2.close();

    switch (file_condition) {
        case 1: print_banner(); cerr << "Input had an empty entry.\n"          << endl; print_usage(argv[0]); return -1;
        case 2: print_banner(); cerr << "1st entry lacked '>'.\n"               << endl; print_usage(argv[0]); return -1;
        case 3: print_banner(); cerr << "Last entry lacked '>'.\n"              << endl; print_usage(argv[0]); return -1;
        case 4: print_banner(); cerr << "At least two sequences are required.\n" << endl; print_usage(argv[0]); return -1;
        default: break;
    }

    // ----- Detect alphabet (nucleotide vs protein) -----------------------
    bool const is_nucl = is_nucleotide_fasta(original_fasta);
    char const* search_label = is_nucl ? "blastn" : "MMseqs2";
    char const* task_hint    = is_nucl
        ? "(blastn task auto-selected from -m sensitivity)"
        : "";

    // ----- Parameter dump -------------------------------------------------
    if (!silence) {
        print_banner();
        cerr << "Settings:\n"
             << "-Input\n"
             << "  file = " << input << "\n"
             << "  # of sequences = " << size << "\n"
             << "  alphabet = " << (is_nucl ? "nucleotide" : "protein") << "\n\n"
             << "-" << search_label << "\n"
             << "  sensitivity = " << sensitivity << " " << task_hint << "\n"
             << "  # of threads = " << threads << "\n\n"
             << "-Hybrid switch\n"
             << "  transitivity threshold = " << threshold << "\n"
             << "  (t  > threshold -> panjep NJ; t <= threshold -> GS split)\n\n"
             << "Progress:\n";
    }

    // ----- All-vs-all bitscore search ------------------------------------
    if (!silence)
        cerr << "-" << search_label << "\n  " << size << "x" << size
             << " pairwise alignment\n  searching...\r" << flush;

    int search_rc = is_nucl
        ? blastn(simple_fasta, search_result, threads, sensitivity)
        : mmseqs(simple_fasta, search_result, threads, sensitivity);
    if (search_rc != 0) {
        cerr << "  " << search_label << " pipeline failed." << endl;
        return -1;
    }

    ifstream ifs2(search_result);
    if (ifs2.fail()) {
        cerr << "  Cannot open " << search_result << "!" << endl;
        return -1;
    }
    if (!silence) cerr << "  done.        " << endl << endl;

    // ----- Similarity matrix W -------------------------------------------
    double* W = nullptr;
    int same_sequence = bl2mat(ifs2, W, size);
    if (!silence && same_sequence > 0)
        cerr << "  <WARNING> " << same_sequence
             << " duplicated sequence pair(s)" << endl << endl;

    auto t_global = transitivity(W, size);
    if (!silence)
        cerr << "  global transitivity = " << t_global << endl << endl;

    // ----- Hybrid tree construction --------------------------------------
    if (!silence) cerr << "-Hybrid (GS / panjep) build\n";

    int gs_splits = 0, nj_subtrees = 0;
    string newick = hybrid_tree(W, size, threshold, silence,
                                gs_splits, nj_subtrees);

    if (!silence) {
        cerr << "\n-Summary\n"
             << "  GS spectral splits : " << gs_splits   << "\n"
             << "  NJ subtrees        : " << nj_subtrees << "\n";
        cerr << "\n------------------------------------------\n" << endl;
    }

    // ----- Optional leaf relabelling --------------------------------------
    if (label == 1) {
        string newick_ann;
        addLABEL(newick, newick_ann, annotation_txt, size);
        cout << newick_ann << endl;
    } else {
        cout << newick << endl;
    }

    delete[] W;
    return 0;
}
