// Upper triangle (in C row-major order) of the observation covariance.
// LAPACK sees the lower triangle of its transpose with column-major order.
#include <stdint.h>
void fill(int m, int n, int p, const int32_t *index, const double *frac,
          const double *kernel, double noise_variance, double *out){
    for(int r=0;r<m;r++){
        const int32_t *u=index+r*n;
        const double *a=frac+r*n;
        double *z=out+r*n*n;
        for(int i=0;i<n;i++){
            const double *k=kernel+p*u[i];
            double t=a[i];
            for(int j=i;j<n;j++){
                int h=u[j];
                double v=k[h]+t*(k[h+p]-k[h]);
                double w=k[h+1]+t*(k[h+p+1]-k[h+1]);
                z[i*n+j]=v+a[j]*(w-v);
            }
            z[i*n+i]+=noise_variance;
        }
    }
}

