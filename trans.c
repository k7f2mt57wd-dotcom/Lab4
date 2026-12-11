/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    if (M == 32 && N == 32) {
        /* 32 x 32: 8x8 blocking, diagonal blocks use registers to avoid
           B-write conflict misses. 12 local ints: 8 for the diagonal values
           plus 4 loop variables are the loops themselves. */
        int bi, bj, i, j, a0, a1, a2, a3, a4, a5, a6, a7;
        for (bi = 0; bi < N; bi += 8) {
            for (bj = 0; bj < M; bj += 8) {
                if (bi == bj) {
                    for (i = 0; i < 8; i++) {
                        a0 = A[bi + i][bj + 0];
                        a1 = A[bi + i][bj + 1];
                        a2 = A[bi + i][bj + 2];
                        a3 = A[bi + i][bj + 3];
                        a4 = A[bi + i][bj + 4];
                        a5 = A[bi + i][bj + 5];
                        a6 = A[bi + i][bj + 6];
                        a7 = A[bi + i][bj + 7];
                        B[bj + 0][bi + i] = a0;
                        B[bj + 1][bi + i] = a1;
                        B[bj + 2][bi + i] = a2;
                        B[bj + 3][bi + i] = a3;
                        B[bj + 4][bi + i] = a4;
                        B[bj + 5][bi + i] = a5;
                        B[bj + 6][bi + i] = a6;
                        B[bj + 7][bi + i] = a7;
                    }
                } else {
                    for (i = bi; i < bi + 8; i++)
                        for (j = bj; j < bj + 8; j++)
                            B[j][i] = A[i][j];
                }
            }
        }
    } else if (M == 64 && N == 64) {
        /* 64 x 64: 8x8 blocks, each block split into 4x4 sub-blocks. Each
           64-element row spans 8 cache sets, so rows i and i+4 collide.
           Phase 1 copies A's top 4 rows into B (top-left in place, top-right
           as a staging area); phase 2 reads A's bottom 4 rows and swaps the
           staged values into their final positions. This keeps every A row
           and B row resident for a single miss each. */
        int i, j, k, a0, a1, a2, a3, a4, a5, a6, a7, tmp;
        for (i = 0; i < N; i += 8) {
            for (j = 0; j < M; j += 8) {
                /* Phase 1: process A's top 4 rows. */
                for (k = 0; k < 4; k++) {
                    a0 = A[i + k][j + 0];
                    a1 = A[i + k][j + 1];
                    a2 = A[i + k][j + 2];
                    a3 = A[i + k][j + 3];
                    a4 = A[i + k][j + 4];
                    a5 = A[i + k][j + 5];
                    a6 = A[i + k][j + 6];
                    a7 = A[i + k][j + 7];
                    B[j + 0][i + k] = a0;
                    B[j + 1][i + k] = a1;
                    B[j + 2][i + k] = a2;
                    B[j + 3][i + k] = a3;
                    B[j + 0][i + 4 + k] = a4;
                    B[j + 1][i + 4 + k] = a5;
                    B[j + 2][i + 4 + k] = a6;
                    B[j + 3][i + 4 + k] = a7;
                }
                /* Phase 2: process A's bottom 4 rows and finalize B. */
                for (k = 0; k < 4; k++) {
                    a0 = A[i + 4][j + k];
                    a4 = A[i + 4][j + k + 4];
                    a1 = A[i + 5][j + k];
                    a5 = A[i + 5][j + k + 4];
                    a2 = A[i + 6][j + k];
                    a6 = A[i + 6][j + k + 4];
                    a3 = A[i + 7][j + k];
                    a7 = A[i + 7][j + k + 4];

                    tmp = B[j + k][i + 4];
                    B[j + k][i + 4] = a0;
                    a0 = tmp;
                    tmp = B[j + k][i + 5];
                    B[j + k][i + 5] = a1;
                    a1 = tmp;
                    tmp = B[j + k][i + 6];
                    B[j + k][i + 6] = a2;
                    a2 = tmp;
                    tmp = B[j + k][i + 7];
                    B[j + k][i + 7] = a3;
                    a3 = tmp;

                    B[j + k + 4][i + 0] = a0;
                    B[j + k + 4][i + 4 + 0] = a4;
                    B[j + k + 4][i + 1] = a1;
                    B[j + k + 4][i + 4 + 1] = a5;
                    B[j + k + 4][i + 2] = a2;
                    B[j + k + 4][i + 4 + 2] = a6;
                    B[j + k + 4][i + 3] = a3;
                    B[j + k + 4][i + 4 + 3] = a7;
                }
            }
        }
    } else {
        /* General case (e.g. 61 x 67): 17x17 blocking. A 17-row tile is a
           poor fit for the 32-set cache, so consecutive tiles do not map
           onto the same sets and conflict misses stay low. */
        int bi, bj, i, j, tmp;
        for (bi = 0; bi < N; bi += 17) {
            for (bj = 0; bj < M; bj += 17) {
                for (i = bi; i < N && i < bi + 17; i++) {
                    for (j = bj; j < M && j < bj + 17; j++) {
                        tmp = A[i][j];
                        B[j][i] = tmp;
                    }
                }
            }
        }
    }
}

/*
 * You can define additional transpose functions below. We've defined
 * a simple one below to help you get started.
 */

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }

}

/*
 * registerFunctions - This function registers your transpose
 *     functions with the driver.  At runtime, the driver will
 *     evaluate each of the registered functions and summarize their
 *     performance. This is a handy way to experiment with different
 *     transpose strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerTransFunction(transpose_submit, transpose_submit_desc);

    /* Register any additional transpose functions */
    registerTransFunction(trans, trans_desc);

}

/*
 * is_transpose - This helper function checks if B is the transpose of
 *     A. You can check the correctness of your transpose by calling
 *     it before returning from the transpose function.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; ++j) {
            if (A[i][j] != B[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}

