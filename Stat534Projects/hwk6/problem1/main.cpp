#include "matrices.h"

double getDeterminant(double **data, int n)
{
    if (n == 1)
    {
        return data[0][0];
    }
    else if (n == 2)
    {
        return data[0][0] * data[1][1] - data[0][1] * data[1][0];
    }
    else
    {
        double det = 0;
        for (int j = 0; j < n; j++)
        {
            double val1 = data[0][j];
            int val2 = pow(-1, j);
            double **m = allocmatrix(n - 1, n - 1);
            for (int l = 1; l < n; l++)
            {
                int index = 0;
                for (int k = 0; k < n; k++)
                {
                    if (k != j)
                    {
                        m[l - 1][index] = data[l][k];
                        index++;
                    }
                }
            }
            double val3 = getDeterminant(m, n - 1);
            det = det + val1 * val2 * val3;
            freematrix(n - 1, m);
        }
        return det;
    }
}

int main()
{
    int n = 10; // sample size
    char datafilename[] = "mybandedmatrix.txt";
    // allocate the data matrix
    double **data = allocmatrix(n, n);
    // read the data
    readmatrix(datafilename, n, n, data);
    // print the data
    printf("Determinant: %.5lf\n", getDeterminant(data, n));
    // free memory
    freematrix(n, data);
    return (1);
}
