/******************************************************************\
| macOS shim: emulate the small slice of LAPACKE that gs uses,       |
| backed by Apple's Accelerate framework (LAPACK Fortran ABI).       |
|                                                                    |
| Resolved before the system header via -Isrc/macos_shim.            |
\******************************************************************/

#ifndef LAPACKE_ACCELERATE_SHIM_H
#define LAPACKE_ACCELERATE_SHIM_H

/* Suppress legacy CLAPACK deprecation noise; we deliberately use the   */
/* Fortran ABI directly because the gs code path is small and stable.  */
#ifdef __clang__
#  pragma clang diagnostic push
#  pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif

#include <Accelerate/Accelerate.h>
#include <stdlib.h>

#define LAPACK_ROW_MAJOR 101
#define LAPACK_COL_MAJOR 102

#ifdef __cplusplus
extern "C" {
#endif

/* Wraps Accelerate's dsyevr_ (Fortran ABI, column-major) so it looks  */
/* like LAPACKE_dsyevr (C, optionally row-major).  Specialised for the */
/* call gs::eigen.cpp makes: range='I', il=iu=2  =>  m == 1.           */
static inline int LAPACKE_dsyevr(int matrix_layout, char jobz, char range,
                                  char uplo, int n, double* a, int lda,
                                  double vl, double vu, int il, int iu,
                                  double abstol, int* m, double* w,
                                  double* z, int ldz, int* isuppz)
{
    /* Symmetric A: row-major 'L' triangle == column-major 'U' triangle. */
    char fortran_uplo = uplo;
    if (matrix_layout == LAPACK_ROW_MAJOR)
        fortran_uplo = (uplo == 'L' || uplo == 'l') ? 'U' : 'L';

    __CLPK_integer fn    = n,   flda = lda, fldz = ldz;
    __CLPK_integer fil   = il,  fiu  = iu;
    __CLPK_doublereal fvl = vl, fvu  = vu, fabstol = abstol;
    __CLPK_integer fm    = 0,   finfo = 0;

    /* __CLPK_integer is `int` for the default (non-ILP64) Accelerate     */
    /* interface, so int* and __CLPK_integer* are layout-compatible.      */
    __CLPK_integer* fisuppz = (__CLPK_integer*)isuppz;

    /* Workspace query.  lwork = liwork = -1 => optimal sizes returned   */
    /* in work[0] / iwork[0].                                            */
    double work_q = 0.0;
    __CLPK_integer iwork_q = 0;
    __CLPK_integer flwork = -1, fliwork = -1;

    dsyevr_(&jobz, &range, &fortran_uplo, &fn, a, &flda,
            &fvl, &fvu, &fil, &fiu, &fabstol,
            &fm, w, z, &fldz, fisuppz,
            &work_q, &flwork, &iwork_q, &fliwork, &finfo);
    if (finfo != 0) { if (m) *m = 0; return (int)finfo; }

    flwork  = (__CLPK_integer)work_q;
    fliwork = iwork_q;
    if (flwork  < 1) flwork  = 1;
    if (fliwork < 1) fliwork = 1;

    double*         work  = (double*)        malloc(sizeof(double)         * (size_t)flwork);
    __CLPK_integer* iwork = (__CLPK_integer*)malloc(sizeof(__CLPK_integer) * (size_t)fliwork);
    if (!work || !iwork) { free(work); free(iwork); if (m) *m = 0; return -99; }

    dsyevr_(&jobz, &range, &fortran_uplo, &fn, a, &flda,
            &fvl, &fvu, &fil, &fiu, &fabstol,
            &fm, w, z, &fldz, fisuppz,
            work, &flwork, iwork, &fliwork, &finfo);

    free(work);
    free(iwork);

    if (m) *m = (int)fm;

    /* Spread the single column-major eigenvector z[0..n-1] into the     */
    /* row-major access pattern the caller expects:  z[p * ldz] = vec[p] */
    if (finfo == 0 && matrix_layout == LAPACK_ROW_MAJOR &&
        (jobz == 'V' || jobz == 'v') && fm == 1 && n > 1 && ldz >= n) {
        for (int i = n - 1; i >= 1; --i)
            z[(size_t)i * (size_t)ldz] = z[i];
    }
    return (int)finfo;
}

#ifdef __cplusplus
}
#endif

#ifdef __clang__
#  pragma clang diagnostic pop
#endif

#endif /* LAPACKE_ACCELERATE_SHIM_H */
