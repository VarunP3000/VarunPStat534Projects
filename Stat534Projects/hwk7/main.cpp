#include "matrices.h"

void makeCovariance(gsl_matrix *covX, gsl_matrix *X)
{
    int n = X->size1;
    int p = X->size2;

    gsl_vector *aux1 = gsl_vector_alloc(n);
    gsl_vector *aux2 = gsl_vector_alloc(n);

    for (int i = 0; i < p; i++)
    {
        for (int j = 0; j < n; j++)
        {
            gsl_vector_set(aux1, j, gsl_matrix_get(X, j, i));
        }
        for (int k = 0; k < p; k++)
        {
            for (int l = 0; l < n; l++)
            {
                gsl_vector_set(aux2, l, gsl_matrix_get(X, l, k));
            }
            double covariance = gsl_stats_covariance(aux1->data, 1, aux2->data, 1, n);
            gsl_matrix_set(covX, i, k, covariance);
        }
    }

    gsl_vector_free(aux1);
    gsl_vector_free(aux2);
}

gsl_matrix *makeCholesky(gsl_matrix *K)
{
    int p = K->size1;
    gsl_matrix *cholesky = gsl_matrix_alloc(p, p);
    gsl_matrix_memcpy(cholesky, K);
    gsl_linalg_cholesky_decomp(cholesky);
    return cholesky;
}

void randomMVN(gsl_rng *mystream, gsl_matrix *samples, gsl_matrix *sigma)
{
    int n = samples->size1;
    int p = samples->size2;

    gsl_matrix *cholesky = makeCholesky(sigma);

    gsl_vector *sample = gsl_vector_alloc(p);

    gsl_vector *finalSample = gsl_vector_alloc(p);

    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < p; j++)
        {
            gsl_vector_set(sample, j, gsl_ran_ugaussian(mystream));
        }
        gsl_blas_dgemv(CblasNoTrans, 1.0, cholesky, sample, 0.0, finalSample);
        gsl_matrix_set_row(samples, i, finalSample);
    }

    gsl_matrix_free(cholesky);
    gsl_vector_free(sample);
    gsl_vector_free(finalSample);
}

int main()
{
    int n = 158;
    int p = 51;
    char datafilename[] = "erdata.txt";

    gsl_matrix *data = gsl_matrix_alloc(n, p);
    FILE *datafile = fopen(datafilename, "r");
    if (datafile == NULL)
    {
        fprintf(stderr, "Cannot open data file [%s]\n", datafilename);
        return 1;
    }
    if (gsl_matrix_fscanf(datafile, data) != 0)
    {
        fprintf(stderr, "File [%s] does not have the required format.\n", datafilename);
        fclose(datafile);
        return 1;
    }
    fclose(datafile);

    gsl_matrix *covariance = gsl_matrix_alloc(p, p);
    makeCovariance(covariance, data);

    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);

    gsl_matrix *samples = gsl_matrix_alloc(10000, p);
    randomMVN(rng, samples, covariance);

    gsl_matrix *sampleCovariance = gsl_matrix_alloc(p, p);
    makeCovariance(sampleCovariance, samples);

    printf("Sample Covariances:\n");
    for (int i = 0; i < p; i++)
    {
        for (int j = 0; j < p; j++)
        {
            printf("%.6f ", gsl_matrix_get(sampleCovariance, i, j));
        }
        printf("\n");
    }

    gsl_matrix_free(data);
    gsl_matrix_free(covariance);
    gsl_matrix_free(samples);
    gsl_matrix_free(sampleCovariance);
    gsl_rng_free(rng);

    return 0;
}
