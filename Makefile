# ============================================================================
# Makefile for sj (Splitting and Joining method for phylogenetic inference)
#
#   Hybrid phylogeny tool combining:
#     - gs     (Graph Splitting; Matsui & Iwasaki 2019)
#     - panjep (Pairwise-Alignment NJ + EP; Matsui 2026)
#
# Build:
#   make                # release build
#   make OMP=0          # disable OpenMP
#   make VERBOSE=1      # show full compile/link flags
#   make CXX=g++        # force a specific compiler
#
# Dependencies (system-provided):
#   - macOS:   Accelerate.framework  (built in; nothing to install)
#              Optional: brew install libomp     (for OpenMP)
#   - Linux:   liblapacke-dev libopenblas-dev    (apt) or equivalent
#              libomp-dev (clang) or g++ (libgomp)
#   - Runtime: MMseqs2  for protein input    (brew install mmseqs2)
#              NCBI BLAST+ for nucleotide input (brew install blast)
# ============================================================================

OS   := $(shell uname -s)
ARCH := $(shell uname -m)

# ---- Compiler --------------------------------------------------------------
ifeq ($(OS),Linux)
    CXX ?= g++
else ifeq ($(OS),Darwin)
    # Conda's cross-compiler wrapper (arm64-apple-darwin*-c++) injects bad
    # libc++ headers; fall back to /usr/bin/clang++.
    ifneq (,$(findstring apple-darwin,$(CXX)))
        CXX := /usr/bin/clang++
    endif
    CXX ?= clang++
else
    CXX ?= c++
endif

CXXFLAGS := -std=c++17 -O3 \
            -fno-math-errno -fno-trapping-math -fno-signed-zeros \
            -Wall -Wextra

_ARM := $(filter arm64 aarch64 armv8% armv7%,$(ARCH))
ifneq (,$(_ARM))
    CXXFLAGS += -march=armv8-a -flax-vector-conversions
else
    CXXFLAGS += -march=native
endif

LDFLAGS  :=
LDLIBS   :=

# ---- LAPACKE / CBLAS -------------------------------------------------------
ifeq ($(OS),Darwin)
    # Accelerate.framework provides CBLAS + LAPACK (Fortran ABI).  Our shim
    # header at src/macos_shim/lapacke.h wraps it as if it were LAPACKE.
    CXXFLAGS += -Isrc/macos_shim
    LDLIBS   += -framework Accelerate
else
    LDLIBS   += -llapacke -lopenblas
endif
LDLIBS += -lm

# ---- OpenMP ----------------------------------------------------------------
OMP    ?= 1
OMP_OK := no

ifeq ($(OMP),1)
  ifeq ($(OS),Darwin)
    _LIBOMP := $(shell brew --prefix libomp 2>/dev/null)
    ifneq ($(_LIBOMP),)
      ifneq (,$(wildcard $(_LIBOMP)/include/omp.h))
        CXXFLAGS += -Xpreprocessor -fopenmp -I$(_LIBOMP)/include
        LDFLAGS  += -L$(_LIBOMP)/lib
        LDLIBS   += -lomp
        OMP_OK   := yes (Homebrew libomp at $(_LIBOMP))
      endif
    endif
    ifeq ($(OMP_OK),no)
        $(warning [OpenMP] libomp not found on macOS; building single-threaded.)
        $(warning           Install with:  brew install libomp)
    endif
  else
    _OMP_TEST := $(shell echo 'int main(){}' | \
                  $(CXX) -fopenmp -x c++ - -o /dev/null 2>/dev/null && echo yes)
    ifeq ($(_OMP_TEST),yes)
        CXXFLAGS += -fopenmp
        LDFLAGS  += -fopenmp
        OMP_OK   := yes ($(CXX) -fopenmp)
    else
        $(warning [OpenMP] $(CXX) does not support -fopenmp.)
    endif
  endif
endif

# ---- Sources / objects -----------------------------------------------------
SRCDIR := src
VPATH  := $(SRCDIR)

OBJECTS := \
    messages.o      \
    eigen.o         \
    transitivity.o  \
    format.o        \
    mmseqs.o        \
    blastn.o        \
    sc_functions.o  \
    sc.o            \
    panjep.o        \
    hybrid.o        \
    main.o

TARGET := sj

.PHONY: all clean info

all: $(TARGET)

$(TARGET): $(OBJECTS)
	@echo "[sj] $(OS)/$(ARCH)  CXX=$(CXX)  OpenMP=$(OMP_OK)"
ifeq ($(VERBOSE),1)
	@echo "  CXXFLAGS = $(CXXFLAGS)"
	@echo "  LDFLAGS  = $(LDFLAGS)"
	@echo "  LDLIBS   = $(LDLIBS)"
endif
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS) $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -I$(SRCDIR) -c $< -o $@

info:
	@echo "OS    = $(OS)"
	@echo "ARCH  = $(ARCH)"
	@echo "CXX   = $(CXX)"
	@echo "OMP   = $(OMP_OK)"
	@echo "FLAGS = $(CXXFLAGS)"
	@echo "LDFL  = $(LDFLAGS)"
	@echo "LIBS  = $(LDLIBS)"

clean:
	$(RM) $(OBJECTS)
