/*
 * mul.c - Matrix multiply C = A * B
 *
 * Each multiply function must have a prototype of the form:
 * void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);
 *
 * A multiply function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);

/*
 * mul_submit - This is the solution multiply function that you will be
 *     graded on for Part C of the assignment. Do not change the
 *     description string "Multiply submission", as the driver searches
 *     for that string to identify the multiply function to be graded.
 *     C starts out holding garbage, so every element of C must be written.
 */
char mul_submit_desc[] = "Multiply submission";
void mul_submit(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i0, j0, k0, i, k;
    int c0, c1, c2, c3, c4, c5, c6, c7;
    int a_val;

    /* Zero C first: it starts out holding garbage and every element must be
       written with the correct dot product. */
    for (i0 = 0; i0 < N; i0++)
        for (j0 = 0; j0 < N; j0++)
            C[i0][j0] = 0;

    /* 8x8x8 blocking with a register accumulator. Each 8-wide slice of a C
       row (c0..c7) is loaded once, accumulated over an 8-deep k block, then
       stored once, so C is touched only at block boundaries. Reading
       B[k][j0..j0+7] walks a full 32-byte cache line (8 ints), so the column
       dependence of B is confined to one cache line at a time. */
    for (i0 = 0; i0 < N; i0 += 8) {
        for (j0 = 0; j0 < N; j0 += 8) {
            for (k0 = 0; k0 < M; k0 += 8) {
                for (i = i0; i < i0 + 8; i++) {
                    c0 = C[i][j0 + 0];
                    c1 = C[i][j0 + 1];
                    c2 = C[i][j0 + 2];
                    c3 = C[i][j0 + 3];
                    c4 = C[i][j0 + 4];
                    c5 = C[i][j0 + 5];
                    c6 = C[i][j0 + 6];
                    c7 = C[i][j0 + 7];
                    for (k = k0; k < k0 + 8; k++) {
                        a_val = A[i][k];
                        c0 += a_val * B[k][j0 + 0];
                        c1 += a_val * B[k][j0 + 1];
                        c2 += a_val * B[k][j0 + 2];
                        c3 += a_val * B[k][j0 + 3];
                        c4 += a_val * B[k][j0 + 4];
                        c5 += a_val * B[k][j0 + 5];
                        c6 += a_val * B[k][j0 + 6];
                        c7 += a_val * B[k][j0 + 7];
                    }
                    C[i][j0 + 0] = c0;
                    C[i][j0 + 1] = c1;
                    C[i][j0 + 2] = c2;
                    C[i][j0 + 3] = c3;
                    C[i][j0 + 4] = c4;
                    C[i][j0 + 5] = c5;
                    C[i][j0 + 6] = c6;
                    C[i][j0 + 7] = c7;
                }
            }
        }
    }
}

/*
 * mul - A simple baseline multiply function, not optimized for the cache.
 */
char mul_desc[] = "Simple i-j-k multiply";
void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            tmp = 0;
            for (k = 0; k < M; k++)
                tmp += A[i][k] * B[k][j];
            C[i][j] = tmp;
        }
    }
}

/*
 * registerFunctions - This function registers your multiply functions
 *     with the driver. At runtime, the driver will evaluate each of the
 *     registered functions and summarize their performance. This is a
 *     handy way to experiment with different multiply strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerMulFunction(mul_submit, mul_submit_desc);

    /* Register any additional multiply functions */
    registerMulFunction(mul, mul_desc);
}

/*
 * is_mul - This helper function checks if C is the product of A and B.
 *     You can check the correctness of your multiply by calling it
 *     before returning from the multiply function.
 */
int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, num;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            num = 0;
            for (k = 0; k < M; k++)
                num += A[i][k] * B[k][j];
            if (num != C[i][j])
                return 0;
        }
    }
    return 1;
}
