#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_statistics.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_blas.h>

void printmatrix(char *filename, gsl_matrix *m);
gsl_matrix *transposematrix(gsl_matrix *m);
void matrixproduct(gsl_matrix *m1, gsl_matrix *m2, gsl_matrix *result);
gsl_matrix *inverse(gsl_matrix *m);
gsl_matrix *MakeSubmatrix(gsl_matrix *M, int *IndRow, int lenIndRow, int *IndColumn, int lenIndColumn);
double logdet(gsl_matrix *m);
