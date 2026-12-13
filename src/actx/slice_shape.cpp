// Z26. Conditional moments on a bounded hyperplane slice.
// Evaluate f(n,x) and the first, second and fourth integrals without alternating sums.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
using Real = long double;
constexpr int maximum=512;

int moments(int n,Real s,double *out) {
    if(n<2 || n>maximum || !(s>0 && s<n)) return 1;
    if(s>n*.5L) s=Real(n)-s;
    if(s<=1.L) {
        // No active upper constraint. Scale a uniform simplex by s.
        out[0]=double(s*s*(n-1)/(Real(n)*(n+1)));
        out[1]=double(4.L*(n-1)*s*s*s*s/((n+1.L)*(n+1.L)*(n+2.L)*(n+3.L)));
        return 0;
    }
    const int k=int(s);
    const Real r=s-k;
    Real f[maximum/2+1]={};
    f[0]=1;
    Real peak=0, I=0, II=0, IV=0;
    for(int m=2;m<=n+4;m++){
        // f[j] is f_m(r+j). Descending order preserves both old knots.
        Real inv=1.L/(m-1);
        for(int j=std::min(k,m-1);j>0;j--){
            Real x=r+j;
            f[j]=(x*f[j]+(m-x)*f[j-1])*inv;
        }
        f[0]*=r*inv;
        if(m==n) peak=f[k];
        if(m<=n || m==n+3) continue;
        for(int j=0;j<=k;j++) {
            const Real l=k-j;
            if(m==n+1) I+=f[j];
            if(m==n+2) II+=(l+1)*f[j];
            if(m==n+4) IV+=((l+1)*(l+2)*(l+3)/6.L)*f[j];
        }
    }
    if(!(peak>0)) return 2;
    const Real a=n-2.L*s;
    const Real one=(a*I+2.L*II)/peak;
    const Real two=((a*a+n)*II-24.L*IV)/peak;
    out[0]=double(s-s*s/n-one);
    out[1]=double(two-one*one);
    return 0;
}
}

extern "C" int slice_shape(int size,int threads,const int64_t *n,const double *s,double *out){
    if(size<=0 || threads<1 || threads>8) return 4;
    int err=0;
    #pragma omp parallel for num_threads(threads) schedule(static,256) reduction(max:err)
    for (int i=0;i<size;i++) {
        if(n[i]<2 || n[i]>maximum){
            err=std::max(err,1);
            continue;
        }
        double *y=out+2LL*i;
        int rc=moments(int(n[i]),s[i],y);
        if(!rc && (!(y[0]>0.) || !(y[1]>0.) || !std::isfinite(y[0]+y[1]))) rc=3;
        err=std::max(err,rc);
    }
    return err;
}
