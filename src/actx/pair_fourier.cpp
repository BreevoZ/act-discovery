// Z124b. Convert real cosine moments of four angular pair measures.
#include <cmath>
#include <vector>
extern "C" int cosine_legendre(const double* c, double* out, int n, int workers) {
    if(n<2 || n>250000 || workers<1 || workers>8) return 1;
    std::vector<double> a(n);
    long double b=1.;
    for(int k=0; k<n; ++k) {
        a[k]=static_cast<double>(b);
        b*= (2.L*k+1.L)/(2.L*k+2.L);
    }
    const double* u=a.data();
    #pragma omp parallel for schedule(dynamic,32) num_threads(workers)
    for(int l=0; l<n; ++l) {
        const int h=l/2;
        const double scale=(l%2==0) ? u[h]*u[h] : 0.;
        double x0=0.,x1=0.,x2=0.,x3=0.;
        const int count=(l+1)/2;
        #pragma omp simd reduction(+:x0,x1,x2,x3)
        for(int j=0; j<count; ++j){
            double wt=2.*u[j]*u[l-j];
            const double* p=c+4*(l-2*j);
            x0+=wt*p[0]; x1+=wt*p[1]; x2+=wt*p[2]; x3+=wt*p[3];
        }
        out[4*l]=x0+scale*c[0];
        out[4*l+1]=x1+scale*c[1];
        out[4*l+2]=x2+scale*c[2];
        out[4*l+3]=x3+scale*c[3];
    }
    return 0;
}
