// Keys cubic interpolation for positions strictly inside a padded chart.
#include <cmath>
static inline void weights(double x,double *v){
    double t=x*x, u=t*x;
    v[0]=-.5*x+t-.5*u;
    v[1]=1.-2.5*t+1.5*u;
    v[2]=.5*x+2.*t-1.5*u;
    v[3]=-.5*t+.5*u;
}

extern "C" int gather(int n,int size,const double *a,const double *x,const double *y,double *result){
    if(n<1 || size<4) return 1;
    for(int k=0;k<n;k++){
        if(!(x[k]>=1. && y[k]>=1. && x[k]<size-2. && y[k]<size-2.)) return 2;
        int i=int(x[k]),j=int(y[k]);
        double u[4],v[4],sum=0.;
        weights(x[k]-i,u); weights(y[k]-j,v);
        for(int q=0;q<4;q++){
            const double *src=a+(j-1+q)*size+i-1;
            double tmp=0.;
            for(int l=0;l<4;l++) tmp+=u[l]*src[l];
            sum+=v[q]*tmp;
        }
        result[k]=sum;
    }
    return 0;
}

