#include "matrices.h"

double marglik(gsl_matrix *data, int lenA, int *A)
{
    int n = data->size1;
    int p = data->size2;

    // Creation of D1 and DA
    gsl_vector *D1 = gsl_vector_alloc(n);
    gsl_matrix *DA = gsl_matrix_alloc(n, lenA);

    for (int i = 0; i < n; i++)
    {
        gsl_vector_set(D1, i, gsl_matrix_get(data, i, 0));
    }

    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < lenA; j++)
        {
            gsl_matrix_set(DA, i, j, gsl_matrix_get(data, i, A[j] - 1));
        }
    }

    // Creation of IA identity matrix
    gsl_matrix *IA = gsl_matrix_alloc(lenA, lenA);
    for (int i = 0; i < lenA; i++)
    {
        gsl_matrix_set(IA, i, i, 1);
    }

    // Creation of DAtranspose
    gsl_matrix *DAtranspose = transposematrix(DA);

    // Product of DAtranspose and DA
    gsl_matrix *m = gsl_matrix_alloc(lenA, lenA);
    matrixproduct(DAtranspose, DA, m);

    // Creation of MA
    gsl_matrix *MA = gsl_matrix_alloc(lenA, lenA);
    for (int i = 0; i < lenA; i++)
    {
        for (int j = 0; j < lenA; j++)
        {
            gsl_matrix_set(MA, i, j, gsl_matrix_get(IA, i, j) + gsl_matrix_get(m, i, j));
        }
    }

    // Creation of MAinverse
    gsl_matrix *MAinverse = inverse(MA);

    // Creation of first three terms in final product
    double term1 = lgamma((n + lenA + 2.0) / 2.0);
    double term2 = lgamma((2.0 + lenA) / 2.0);
    double term3 = (-1.0 / 2.0) * logdet(MA);

    // D1 transpose times D1
    double sum = 0;
    for (int i = 0; i < n; i++)
    {
        sum += (gsl_vector_get(D1, i) * gsl_vector_get(D1, i));
    }

    // Turn D1 into a matrix to take its transpose
    gsl_matrix *D1_matrix = gsl_matrix_alloc(n, 1);
    for (int i = 0; i < n; i++)
    {
        gsl_matrix_set(D1_matrix, i, 0, gsl_vector_get(D1, i));
    }
    gsl_matrix *D1transpose = transposematrix(D1_matrix);

    // Product of D1transpose and DA which we will call x
    gsl_matrix *x = gsl_matrix_alloc(1, lenA);
    matrixproduct(D1transpose, DA, x);

    // Product of x and inverse of MA which we will call y
    gsl_matrix *y = gsl_matrix_alloc(1, lenA);
    matrixproduct(x, MAinverse, y);

    // Product of y and transpose of DA which we will call z
    gsl_matrix *z = gsl_matrix_alloc(1, n);
    matrixproduct(y, DAtranspose, z);

    // Product of z and D1 which we will call end
    double end = 0;
    for (int i = 0; i < n; i++)
    {
        end += gsl_matrix_get(z, 0, i) * gsl_vector_get(D1, i);
    }

    // We finally create term 4
    double term4 = -((n + lenA + 2.0) / 2.0) * log(1 + sum - end);
    double result = term1 - term2 + term3 + term4;

    // free up the memory
    gsl_vector_free(D1);
    gsl_matrix_free(DA);
    gsl_matrix_free(IA);
    gsl_matrix_free(DAtranspose);
    gsl_matrix_free(m);
    gsl_matrix_free(MA);
    gsl_matrix_free(MAinverse);
    gsl_matrix_free(D1transpose);
    gsl_matrix_free(x);
    gsl_matrix_free(y);
    gsl_matrix_free(z);
    gsl_matrix_free(D1_matrix);
    return result;
}

int main()
{
    int n = 158; // sample size
    int p = 51;  // number of variables
    int i;
    int A[] = {2, 5, 10}; // indices of the variables present in the regression
    int lenA = 3;         // number of indices
    char datafilename[] = "erdata.txt";
    // allocate the data matrix
    gsl_matrix *data = gsl_matrix_alloc(n, p);
    // read the data
    FILE *datafile = fopen(datafilename, "r");
    if (NULL == datafile)
    {
        fprintf(stderr, "Cannot open data file [%s]\n", datafilename);
        return (0);
    }
    if (0 != gsl_matrix_fscanf(datafile, data))
    {
        fprintf(stderr, "File [%s] does not have the required format.\n", datafilename);
        return (0);
    }
    fclose(datafile);
    printf("Marginal likelihood of regression [1|%d", A[0]);
    for (i = 1; i < lenA; i++)
    {
        printf(",%d", A[i]);
    }
    printf("] = %.5lf\n", marglik(data, lenA, A));
    // free memory
    gsl_matrix_free(data);
    return (1);
}
