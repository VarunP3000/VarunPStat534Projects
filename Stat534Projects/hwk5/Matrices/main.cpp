#include "matrices.h"

double marglik(int n, int p, double **data, int lenA, int A[])
{
    // Creation of D1 and DA
    double *D1 = (double *)malloc(n * sizeof(double));
    double **DA = allocmatrix(n, lenA);
    for (int i = 0; i < n; i++)
    {
        D1[i] = data[i][0];
    }
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < lenA; j++)
        {
            DA[i][j] = data[i][A[j] - 1];
        }
    }

    // Creation of IA identity matrix
    double **IA = allocmatrix(lenA, lenA);
    for (int i = 0; i < lenA; i++)
    {
        IA[i][i] = 1;
    }

    // Creation of DAtranspose
    double **DAtranspose = transposematrix(n, lenA, DA);

    // Product of DAtranspose and DA
    double **m = allocmatrix(lenA, lenA);
    matrixproduct(lenA, n, lenA, DAtranspose, DA, m);

    // Creation of MA
    double **MA = allocmatrix(lenA, lenA);
    for (int i = 0; i < lenA; i++)
    {
        for (int j = 0; j < lenA; j++)
        {
            MA[i][j] = IA[i][j] + m[i][j];
        }
    }

    // Creation of MAinverse
    double **MAinverse = allocmatrix(lenA, lenA);
    copymatrix(lenA, lenA, MA, MAinverse);
    inverse(lenA, MAinverse);

    // Creation of first three terms in final product
    double term1 = lgamma((n + lenA + 2.0) / 2.0);
    double term2 = lgamma((lenA + 2.0) / 2.0);
    double term3 = (-1.0 / 2.0) * logdet(lenA, MA);

    // D1 transpose times D1 which we will call sum
    double sum = 0;
    for (int i = 0; i < n; i++)
    {
        sum += (D1[i] * D1[i]);
    }

    // Turn D1 into a matrix to take its transpose
    double **D1_matrix = allocmatrix(n, 1);
    for (int i = 0; i < n; i++)
    {
        D1_matrix[i][0] = D1[i];
    }
    double **D1transpose = transposematrix(n, 1, D1_matrix);

    // Product of D1transpose and DA which we will call x
    double **x = allocmatrix(1, lenA);
    matrixproduct(1, n, lenA, D1transpose, DA, x);

    // Product of x and inverse of MA which we will call y
    double **y = allocmatrix(1, lenA);
    matrixproduct(1, lenA, lenA, x, MAinverse, y);

    // Product of y and transpose of DA which we will call z
    double **z = allocmatrix(1, n);
    matrixproduct(1, lenA, n, y, DAtranspose, z);

    // Product of z and D1 which we will call end
    double **end = allocmatrix(1, 1);
    matrixproduct(1, n, 1, z, D1_matrix, end);

    // We finally create term 4
    // We want the value stored in end, since end is a 1x1 matrix we can just use end[0][0]
    double aux = -(n + lenA + 2.0) / 2.0;
    double term4 = (aux)*log(1 + sum - end[0][0]);

    // Free up the memory
    free(D1);
    freematrix(n, DA);
    freematrix(lenA, IA);
    freematrix(lenA, DAtranspose);
    freematrix(lenA, m);
    freematrix(lenA, MA);
    freematrix(lenA, MAinverse);
    freematrix(lenA, D1transpose);
    freematrix(lenA, x);
    freematrix(lenA, y);
    freematrix(lenA, z);
    freematrix(lenA, end);

    return (term1 - term2 + term3 + term4);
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
    double **data = allocmatrix(n, p);
    // read the data
    readmatrix(datafilename, n, p, data);
    printf("Marginal likelihood of regression [1|%d", A[0]);
    for (i = 1; i < lenA; i++)
    {
        printf(",%d", A[i]);
    }
    printf("] = %.5lf\n", marglik(n, p, data, lenA, A));
    // free memory
    freematrix(n, data);
    return (1);
}
