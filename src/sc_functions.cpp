/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <map>
#include <utility>
#include <vector>

#include "sc_functions.h"

#ifdef _OPENMP
#  include <omp.h>
#endif

using namespace std;

void subMATRIX(double* const (&Wo), double* (&W), double* (&D), vector<int> const& res, int const num){

  int N = res.size();

  // Pre-compute the dense->original index map so each output row can be
  // filled independently in parallel (no shared rn/cn counter).
  vector<int> dense_idx;
  dense_idx.reserve(N);
  for(int i=0; i<N; i++) if(res[i] == num) dense_idx.push_back(i);

  int s = static_cast<int>(dense_idx.size());

#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for(int rn=0; rn<s; rn++){
    int ro = dense_idx[rn];
    double Drn = 0;
    for(int cn=0; cn<s; cn++){
      int co = dense_idx[cn];
      double p = Wo[ro*N+co];
      W[rn*s+cn] = p;
      Drn += p;
    }
    D[rn] = Drn;
  }

#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for(int p = 0; p<s; p++){
    D[p] = 1/sqrt(D[p]);
  }
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////

//Best cut position
typedef pair<double, int> P;
bool comp(const P &a, const P &b){
  return a.first > b.first;
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////

void whichCUT(double* const (&z), int const col, double* const (&D), int*& qi, int& cut, int const N){
  vector<P> pairs(N);
  double* qs = new double[N]();

  //Inner product: <eigenvector,D>
#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for(int p = 0; p < N; p++){
    pairs[p] = make_pair(z[col+p*N]*D[p], p);
  }

  //Sorting values
  sort(pairs.begin(), pairs.end(), comp);
  for(int p = 0; p < N; p++){
    qs[p] = pairs[p].first;
    qi[p] = pairs[p].second;
  }

  // Best gap position.  Parallel reduction with custom max-by-key:
  // find n in [0, N-2] maximising |qs[n]-qs[n+1]|.
  cut = 0;
  double best = 0;
#ifdef _OPENMP
  int    cut_local;
  double best_local;
  #pragma omp parallel private(cut_local, best_local)
  {
    cut_local  = 0;
    best_local = 0;
    #pragma omp for schedule(static) nowait
    for(int n = 0; n < N-1; n++){
      auto def = std::abs(qs[n] - qs[n+1]);
      if(def > best_local){
        cut_local  = n;
        best_local = def;
      }
    }
    #pragma omp critical
    if(best_local > best){
      cut  = cut_local;
      best = best_local;
    }
  }
#else
  for(int n = 0; n < N-1; n++){
    auto def = std::abs(qs[n] - qs[n+1]);
    if(def > best){
      cut  = n;
      best = def;
    }
  }
#endif

  delete[] qs;
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////

void splitVECTOR(vector<int> const& res, int const num, int* const (&qi), int const cut, vector<int>& a, vector<int>& b, int const N){

  vector<int> index;
  int n = 0;
  for(int v: res){
    if(v == num){
      index.push_back(n);
    }
    n ++;
  }

  for(int p = 0; p <=cut; p++){
    a.push_back(index[qi[p]]);
  }
  for(int p = cut+1; p < N; p++){
    b.push_back(index[qi[p]]);
  }
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////
