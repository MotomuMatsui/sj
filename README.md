# sj (Splitting and Joining for phylogenetic inference)

A hybrid phylogeny construction tool that fuses two existing methods:

- **gs** (Graph Splitting) — Matsui & Iwasaki (2019), <https://github.com/MotomuMatsui/gs>
- **panjep** (Pairwise-Alignment Neighbor Joining + Edge Perturbation) — Matsui (2026), <https://github.com/MotomuMatsui/panjep>

## Idea

The Graph Splitting (GS) method is designed for the early divergence of large
protein families (low signal-to-noise distances). When the underlying
similarity graph becomes locally dense, however, the Neighbor-Joining
estimator from **panjep** becomes a more accurate choice. `sj`
decides per-clade which estimator to run based on the **transitivity** of
the clade's similarity submatrix:

```
for every clade C in the tree being built:
    t  =  transitivity(W_C)            # already defined in gs/transitivity.cpp
    if t <= T:                          # T defaults to 0.68
        spectral_clustering(W_C) -> two children, recurse
    else:
        run panjep NJSolver on W_C -> sub-Newick (with branch lengths)
```

The top of the tree therefore typically grows under GS (low transitivity at
the root of an ancient family), while well-resolved subclades are handed off
to NJ, which provides branch lengths.

## Build

### Dependencies
- A C++17 compiler
- LAPACK + CBLAS — on macOS this is **Accelerate.framework** (built-in), on
  Linux install `liblapacke-dev` + `libopenblas-dev`
- OpenMP — `libomp` on macOS (`brew install libomp`); `libgomp` ships with `g++`
- **MMseqs2** at runtime for protein input — `brew install mmseqs2` or `conda install -c bioconda mmseqs2`
- **NCBI BLAST+** at runtime for nucleotide input — `brew install blast` or `conda install -c bioconda blast`

### Compile
```sh
make                # release build
make OMP=0          # disable OpenMP
make CXX=g++        # force a specific compiler
make VERBOSE=1      # show full compile/link flags
make info           # print the detected build configuration
```

## Usage

```
sj [options] input.fasta > output.nwk

  -T FLOAT  transitivity threshold; clades with t > T are resolved by NJ
            instead of GS spectral clustering.  range (0, 1].  default: 0.68
  -t INT    threads (drives both the search engine and internal OpenMP
            parallelism).  default: 1
  -m FLOAT  search sensitivity [1, 7.5].  default: 7.5
              protein   -> MMseqs2 -s
              nucleotide -> blastn -task auto-selected:
                            <3: megablast, <5: dc-megablast,
                            <7: blastn,   >=7: blastn-short
  -l        label leaves with original FASTA names (not numeric IDs)
  -s        silent mode (suppress per-clade progress on stderr)
  -h        show help
  -v        show version banner and exit
```

The input alphabet is auto-detected: if ≥ 90% of the (sampled, non-gap)
residues are nucleotide letters, the pipeline uses **blastn**; otherwise it
uses **MMseqs2**.  The downstream tree-construction algorithm is identical
in both cases.

Example progress on the bundled 10-sequence test set, with the default
threshold `T = 0.68`:

```
  [depth=0 size=10 transitivity=0.521739] -> GS split
  [depth=1 size=8  transitivity=0.616438] -> GS split
  [depth=2 size=7  transitivity=0.647059] -> GS split
  [depth=3 size=6  transitivity=0.72973 ] -> NJ (panjep)
```

## Output

A single Newick line on stdout.  Subtrees emitted by GS carry **no branch
lengths** (GS itself only resolves topology).  Subtrees emitted by NJ carry
branch lengths derived from `d = -log(similarity)`, capped at 5.0.  This is
intentional: branch lengths are only added where they have been estimated.

## Layout

```
src/
  main.cpp           # CLI driver
  hybrid.{h,cpp}     # the fusion algorithm
  transitivity.cpp   # (from gs)  triangle-count transitivity on the similarity graph
  sc.cpp, sc_functions.cpp   # (from gs)  spectral clustering split
  eigen.cpp          # (from gs)  LAPACK eigensolver wrapper
  format.cpp         # FASTA parsing, alphabet detection, search-result parsing
  mmseqs.cpp         # MMseqs2 invocation, protein path (fork/execvp, no shell)
  blastn.cpp         # NCBI blastn invocation, nucleotide path (fork/execvp)
  messages.cpp       # banner / usage
  panjep.{cpp,hpp}   # (from panjep)  NJSolver class
  macos_shim/        # tiny shims so the LAPACKE/CBLAS calls map to Accelerate
```

## License
This software is distributed under the GNU GPL, see [LICENSE](LICENSE)   
Copyright &copy; Motomu Matsui

## Author
[Motomu Matsui](https://sites.google.com/site/motomumatsui/)

## Reference
Frederic Lemoine, Jean-Baka Domelevo Entfellner, Eduan Wilkinson, Damien Correia, Miraine Davila Felipe, Tulio De Oliveira, and Olivier Gascuel, Renewing Felsensteins phylogenetic bootstrap in the era of big data, Nature, 2018    
Motomu Matsui and Wataru Iwasaki, Graph Splitting: A Graph-Based Approach for Superfamily-Scale Phylogenetic Tree Reconstruction, Systematic Biology, 2019    

## Acknowledgements
This package includes the LAPACKE/CBLAS (Univ. of Tennessee; Univ. of California, Berkeley; Univ. of Colorado Denver; and NAG Ltd.) and MMseqs (S&ouml;ding Laboratory) packages. The authors give special thanks to both teams. You can get the detailed information from http://www.netlib.org/lapack/ and https://github.com/soedinglab/MMseqs2.

