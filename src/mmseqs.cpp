/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include <algorithm>
#include <cctype>
#include <dirent.h>
#include <fcntl.h>
#include <iostream>
#include <regex>
#include <stdio.h>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "mmseqs.h"

using namespace std;

namespace {

// fork/execvp wrapper.  Never goes through a shell, so file paths
// containing whitespace, ';', '$', etc. cannot be misinterpreted.
// stdout/stderr of the child are redirected to /dev/null.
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

// RAII guard: removes a directory tree on destruction.
struct ScopedTempDir {
    string path;
    explicit ScopedTempDir(string p) : path(std::move(p)) {}
    ~ScopedTempDir() { if (!path.empty()) run_safe({"rm", "-rf", path}); }
    ScopedTempDir(ScopedTempDir const&)            = delete;
    ScopedTempDir& operator=(ScopedTempDir const&) = delete;
};

} // anonymous namespace

int mmseqs(string const& fst, string const& output,
           string const& threads, string const& sensitivity) {
    // File I/O
    regex re(R"(_simple\.fst$)"); // matches the suffix added by main.cpp
    auto DB     = regex_replace(fst, re, "_DB");
    auto result = regex_replace(fst, re, "_result");
    auto tmp    = regex_replace(fst, re, "_tmp");

    // mkdir tmp (ignore EEXIST so reruns are idempotent)
    if (mkdir(tmp.c_str(), S_IRWXU | S_IRGRP | S_IROTH) != 0 && errno != EEXIST) {
        cerr << "  Cannot create tmp directory '" << tmp << "'." << endl;
        return -1;
    }
    ScopedTempDir tmp_guard(tmp);

    // 1. createdb
    if (!run_safe({"mmseqs", "createdb", fst, DB})) {
        cerr << "  mmseqs createdb failed." << endl;
        return -1;
    }

    // 2. search (self vs self)
    if (!run_safe({"mmseqs", "search", DB, DB, result, tmp,
                   "--threads", threads, "-e", "10", "-s", sensitivity})) {
        cerr << "  mmseqs search failed." << endl;
        return -1;
    }

    // 3. convertalis -> tabular bitscore output
    if (!run_safe({"mmseqs", "convertalis", DB, DB, result, output,
                   "--format-mode", "0"})) {
        cerr << "  mmseqs convertalis failed." << endl;
        return -1;
    }

    // Delete intermediate DB files (the tmp directory is cleaned by ScopedTempDir).
    // mmseqs createdb produces: <DB>, .dbtype, .index, .lookup, .source,
    //                           _h, _h.dbtype, _h.index
    // mmseqs search may split the output into <result>.0, <result>.1, ...
    auto remove_db_files = [](string const& base) {
        static char const* const suffixes[] = {
            "", ".dbtype", ".index", ".lookup", ".source",
            "_h", "_h.dbtype", "_h.index"};
        for (auto const* s : suffixes) remove((base + s).c_str());

        auto const slash = base.find_last_of('/');
        string const dir  = (slash == string::npos) ? "." : base.substr(0, slash);
        string const file = (slash == string::npos) ? base : base.substr(slash + 1);
        string const stem = file + ".";
        DIR* d = opendir(dir.c_str());
        if (!d) return;
        while (auto* ent = readdir(d)) {
            string const name = ent->d_name;
            if (name.rfind(stem, 0) != 0) continue;
            string const tail = name.substr(stem.size());
            if (!tail.empty() &&
                all_of(tail.begin(), tail.end(),
                       [](unsigned char c) { return isdigit(c); })) {
                remove((dir + "/" + name).c_str());
            }
        }
        closedir(d);
    };
    remove_db_files(DB);
    remove_db_files(result);
    return 0;
}
