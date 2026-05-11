/******************************************************************\
| sj: hybrid Graph-Splitting + PANJEP phylogeny construction         |
\******************************************************************/

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "format.h"

#ifdef _OPENMP
#  include <omp.h>
#endif

using namespace std;

// Parsing multiple fasta file
int readFASTA(ifstream& ifs, ofstream& ofs1, ofstream& ofs2, int& row){

  int info = 0;

  //Input & Output
  int id = 1;
  int f1 = 0;
  int f2 = 0;

  string line;
  while(getline(ifs, line)){
    if(!line.empty() && line.back() == '\r') line.pop_back(); // strip CR
    if(!line.empty() && line[0] == '>'){
      if(f1==1){
	info = 1; //empty entry
	break;
      }
      else{
	auto name = line.substr(1);
	ofs1 << id << "\t" << name << "\n";
	ofs2 << '>' << id << "\n";

	id ++;
	f1 = 1;
	f2 = 1;
      }
    }
    else{
      if(f2==0){
	info = 2; //empty entry (1st entry lacked ">")
	break;
      }
      else{
	ofs2 << line << "\n";
	f1 = 0;
      }
    }
  }

  // # of sequence (= row size of sequence similarity matrix)
  row = id - 1;

  ofs1.close();
  ofs2.close();

  if(f1==1){
    info = 3; // empty entry (last entry lacked a sequence data)
  }
  else if(info==0 && row < 2){
    info = 4; // more than two sequences are required
  }

  return info;
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////

// Parsing mmseqs result file
int bl2mat(ifstream& ifs, double*& W, int const& size){

  //File I/O
  double* S = new double[size*size](); // Bit score matrix
          W = new double[size*size](); // Sequence similarity matrix

  //Reading lines
  int x = 1; // Sequence IDs (query)
  int y = 1; // Sequence IDs (target)
  double b = 0; // Bit scores calculated by MMseqs
  string line, chr;
  while(getline(ifs, line)){
    //Split lines
    istringstream stream(line);

    int pos = 0;
    while(getline(stream, chr, '\t')){
      if(pos == 0){
	x = stoi(chr) -1;
      }
      else if(pos == 1){
	y = stoi(chr) -1;
      }
      else if(pos == 11){
	b = stod(chr);
      }
      pos ++;
    }

    auto p = x*size+y;
    auto s = S[p];
    S[p] = s>b? s:b;
  }

  int same_sequence = 0;

#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 16) reduction(+:same_sequence) if(size >= 256)
#endif
  for(int x = 0; x < size; x ++){
    for(int y = x+1; y < size; y ++){
      auto xy = S[x*size+y];
      auto yx = S[y*size+x];
      auto xx = S[x*size+x];
      auto yy = S[y*size+y];

      auto comp = xy+yx;
      auto self = xx+yy;
      auto sss  = self>0? comp/self:0;

      W[x*size+y] = sss;
      W[y*size+x] = sss;

      if(sss==1){
	same_sequence++;
      }
    }
    W[x*size+x] = 1;
  }

  delete[] S;
  return same_sequence;
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////

void addLABEL(string const& newick, string& newick_ann, string const& annotation_txt, int const& size){

  //File I/O
  ifstream ifs(annotation_txt);   // Annotation file
  string* L = new string[size](); // LABEL: ID->Annotation

  string line, chr;
  while(getline(ifs, line)){

    int pos = 0;
    int id  = 0;
    string ann;
    //Split lines
    istringstream stream(line);
    while(getline(stream, chr, '\t')){
      if(pos == 0){
        id = stoi(chr)-1;
      }
      else if(pos == 1){
        ann = string(chr);
	break;
      }
      pos ++;
    }

    L[id] = ann;
  }

  newick_ann = "";
  int N = newick.size();
  int s = 0;
  string id = "";
  stringstream ss_ann;

  for(int n=0; n<N; n++){
    auto p = newick[n];

    if(p == '('){
      ss_ann << p;

      s = 1;
    }
    else if(p == ')'){
      if(id.size() > 0){
	ss_ann << '"' << L[stoi(id)-1] << '"';
	id = "";
      }
      ss_ann << p;
      s = 0;
    }
    else if(p == ','){
      if(id.size() > 0){
	ss_ann << '"' << L[stoi(id)-1] << '"';
	id = "";
      }
      ss_ann << p;
      s = 1;
    }
    else if(s==1){
      id += {p};
    }
    else{
      ss_ann << p;
    }
  }

  newick_ann = ss_ann.str();
  delete[] L;
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////

bool is_nucleotide_fasta(string const& path){
  ifstream ifs(path);
  if(!ifs) return false;

  long long total = 0, nucl = 0;
  string line;
  while(getline(ifs, line)){
    if(!line.empty() && line.back() == '\r') line.pop_back();
    if(line.empty() || line[0] == '>') continue;

    for(unsigned char c : line){
      if(c == '-' || c == '.' || c == ' ' || c == '\t') continue;
      ++total;
      // Case-insensitive membership in {A,C,G,T,U,N} + IUPAC ambiguity codes.
      unsigned char const lc = c | 0x20u;
      if(lc=='a'||lc=='c'||lc=='g'||lc=='t'||lc=='n'||lc=='u'||
         lc=='w'||lc=='s'||lc=='m'||lc=='k'||lc=='r'||lc=='y'||
         lc=='b'||lc=='d'||lc=='h'||lc=='v'){
        ++nucl;
      }
    }
    if(total > 50000) break; // sample is sufficient
  }
  return total > 0 && (nucl * 100 / total) >= 90;
}

//////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////
