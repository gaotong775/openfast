/*
 * #228 FAST sparse linear solve shim (SuperLU C driver).
 *
 * Solves G * X = B for a sparse n x n G given in CSC form (0-based, CompCol) and up
 * to two dense column-major right-hand-side blocks, using the SuperLU simple driver
 * dgssv (partial pivoting, COLAMD column ordering). Equilibration is disabled because
 * the FAST glue code already applies its own row/column preconditioning
 * (FAST_ModGlue%Precondition) around this call.
 *
 * Rationale: FAST_ModGlue%CalcGlueStateMatrices used to form G densely and factor it
 * with LAPACK getrf/getrs (3429x3429 for the dual-rotor case, 85-110 s per
 * linearization). Sparse LU on the same G has ~1.9x fill (audit/routeC_probe) and
 * brings the dual-rotor linearization down to ~14 s.
 *
 * Factorization reuse (#229-1) was measured and deliberately not adopted:
 *   - dgssv on the dual G: factor + 1 RHS = 0.222 s, factor + 4002 RHS = 4.948 s,
 *     so the factorization is only ~4.5 % of a block solve; the rest is the dense
 *     triangular solve over nnz(L+U) = 9.6e5 for thousands of right-hand sides.
 *   - dgssvx(Fact=FACT) is unusable from this library build: with work=NULL it
 *     faults inside dQuerySpace (L/U not yet initialized), and with a caller work
 *     array dgstrf overruns it. dgstrf+dgstrs by hand (sp_preorder) produced wrong
 *     solutions on the real G, and dgstrs after dgssv returned stale factors.
 * Net gain would be <=1.6 % of the linearization, so the two independent dgssv
 * calls are kept on purpose (minimal-risk rule of the dual-rotor branch).
 *
 * Original code: Apache-2.0 OpenFAST; this shim links against BSD-licensed SuperLU.
 */
#include <stdlib.h>
#include <string.h>

#include "slu_ddefs.h"

/* Factor and solve one dense RHS block with dgssv (G itself is not modified). */
static void solve_block(int n, int nnz, int *colptr, int *rowind, double *nzval,
                        int nrhs, double *B, int ldb, int *info)
{
    superlu_options_t options;
    SuperLUStat_t stat;
    SuperMatrix A, L, U, Bmat;
    int *perm_c = NULL, *perm_r = NULL;

    set_default_options(&options);
    options.ColPerm    = COLAMD;
    options.IterRefine = NOREFINE;
    options.Equil      = NO;        /* production code preconditions G itself */
    options.Fact       = DOFACT;

    StatInit(&stat);
    dCreate_CompCol_Matrix(&A, n, n, nnz, nzval, rowind, colptr, SLU_NC, SLU_D, SLU_GE);
    dCreate_Dense_Matrix(&Bmat, n, nrhs, B, ldb, SLU_DN, SLU_D, SLU_GE);

    perm_c = intMalloc(n);
    perm_r = intMalloc(n);

    dgssv(&options, &A, perm_c, perm_r, &L, &U, &Bmat, &stat, info);
    Destroy_SuperMatrix_Store(&Bmat);   /* dgssv allocates and frees L/U itself */

    StatFree(&stat);
    SUPERLU_FREE(perm_c);
    SUPERLU_FREE(perm_r);
    Destroy_SuperMatrix_Store(&A);
}

/* Solve the RHS blocks. Returns SuperLU info (0 on success). */
static int solve_blocks(int n, int nnz, int *colptr, int *rowind, double *nzval,
                        int nrhs1, double *B1, int ldb1,
                        int nrhs2, double *B2, int ldb2)
{
    int info = 0;

    if (nrhs1 > 0 && B1 != NULL)
        solve_block(n, nnz, colptr, rowind, nzval, nrhs1, B1, ldb1, &info);
    if (info != 0) return info;

    if (nrhs2 > 0 && B2 != NULL)
        solve_block(n, nnz, colptr, rowind, nzval, nrhs2, B2, ldb2, &info);

    return info;
}

/*
 * n       : system dimension
 * nnz     : nonzeros in CSC arrays
 * colptr  : CSC column pointers, length n+1, 0-based  (not modified)
 * rowind  : CSC row indices, length nnz, 0-based      (not modified)
 * nzval   : CSC values, length nnz                    (not modified)
 * nrhs1/2 : number of right-hand-side columns in B1/B2 (0 to skip a block)
 * B1/B2   : dense column-major RHS blocks, overwritten by the solution
 * info    : SuperLU status (0 = success)
 *
 * Returns 0 on success, otherwise the SuperLU info code.
 */
int fast_sparse_lu_solve(int n, int nnz, int *colptr, int *rowind, double *nzval,
                         int nrhs1, double *B1, int ldb1,
                         int nrhs2, double *B2, int ldb2,
                         int *info)
{
    int ierr;

    if (info != NULL) *info = -1;

    ierr = solve_blocks(n, nnz, colptr, rowind, nzval,
                        nrhs1, B1, ldb1, nrhs2, B2, ldb2);

    if (info != NULL) *info = ierr;
    return ierr;
}

/*
 * Sparse-glue switch: OPENFAST_SPARSE_GLUE=0/unset -> dense LAPACK path (default),
 * 1 -> sparse assembly + SuperLU solve, 2 -> same plus timing lines on stderr.
 */
int fast_sparse_glue_mode(void)
{
    const char *v = getenv("OPENFAST_SPARSE_GLUE");
    if (v == NULL || *v == '\0') return 0;
    return atoi(v);
}
