/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include <cerrno>
#include <cstdlib>
#include <fcntl.h>
#include <iostream>
#include <regex>
#include <stdio.h>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "blastn.h"

using namespace std;

namespace {

// fork/execvp wrapper.  See mmseqs.cpp for the same pattern.
bool run_safe(vector<string> const& args) {
    vector<char const*> argv;
    argv.reserve(args.size() + 1);
    for (auto const& a : args) argv.push_back(a.c_str());
    argv.push_back(nullptr);

    pid_t pid = fork();
    if (pid < 0) return false;
    if (pid == 0) {
        int fd = open("/dev/null", O_WRONLY);
        if (fd >= 0) {
            dup2(fd, STDOUT_FILENO);
            dup2(fd, STDERR_FILENO);
            close(fd);
        }
        execvp(argv[0], const_cast<char**>(argv.data()));
        _exit(127);
    }
    int status = 0;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) return false;
    }
    return WIFEXITED(status) && WEXITSTATUS(status) == 0;
}

char const* sens_to_task(string const& sensitivity) {
    double s = atof(sensitivity.c_str());
    if (s <  3.0) return "megablast";
    if (s <  5.0) return "dc-megablast";
    if (s <  7.0) return "blastn";
    return "blastn-short";
}

} // anonymous namespace

int blastn(string const& fst, string const& output,
           string const& threads, string const& sensitivity) {
    // Verify binaries.  We fail fast here so the user gets a clear message
    // rather than a generic "blastn search failed" later.
    if (!run_safe({"blastn", "-version"})) {
        cerr << "  blastn not found in PATH (install NCBI BLAST+: brew install blast)." << endl;
        return -1;
    }
    if (!run_safe({"makeblastdb", "-version"})) {
        cerr << "  makeblastdb not found in PATH (install NCBI BLAST+)." << endl;
        return -1;
    }

    // Derive DB path from the simple-fasta path.
    regex re(R"(_simple\.fst$)");
    auto DB = regex_replace(fst, re, "_DB");

    // 1. makeblastdb (nucleotide).  -blastdb_version 4 keeps the file set
    //    small and well-known (.nhr, .nin, .nsq) for cleanup below.
    if (!run_safe({"makeblastdb",
                   "-in",  fst,
                   "-dbtype", "nucl",
                   "-out",  DB,
                   "-blastdb_version", "4"})) {
        cerr << "  makeblastdb failed." << endl;
        return -1;
    }

    // 2. blastn self vs self.  Default -outfmt 6 emits the standard 12-column
    //    tabular layout (query, subject, ..., bitscore at column 12) that
    //    bl2mat already understands.
    char const* task = sens_to_task(sensitivity);
    if (!run_safe({"blastn",
                   "-task",        task,
                   "-query",       fst,
                   "-db",          DB,
                   "-out",         output,
                   "-outfmt",      "6",
                   "-evalue",      "10",
                   "-num_threads", threads})) {
        cerr << "  blastn search failed." << endl;
        return -1;
    }

    // Clean up DB files (v4: 3 files).
    string const extension[3] = {".nhr", ".nin", ".nsq"};
    for (auto const& e : extension) {
        remove((DB + e).c_str());
    }
    return 0;
}
