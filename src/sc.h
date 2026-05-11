/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#ifndef SC_H
#define SC_H

#include <algorithm>
#include <tuple>
#include <vector>

#include "eigen.h"
#include "sc_functions.h"

using namespace std;

tuple<vector<int>,vector<int>> spectral_clustering(double* const& oW, vector<int> const& res, int const& num);

#endif /*SC_H*/
