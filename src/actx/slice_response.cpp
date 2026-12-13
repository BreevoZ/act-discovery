// Z27. Conditional mean counts and covariance with normalized dispersion.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
using Real = long double;
constexpr int maximum=512;
struct Primitive {Real one=0, two=0, three=0;};
struct Result {Real n=0, net=0;};

// First three successive integrals of the uniform sum density f_m at t.
Primitive primitive(int m,Real t){
    Primitive o;
    if(t<=0) return o;
    int k=int(t);
    Real r=t-k;
    Real f[maximum/2+1];
    f[0]=1;
    for(int h=2;h<=m+3;h++){
        Real inv=1.L/(h-1);
        if(h-1<=k) f[h-1]=0;
        for(int j=std::min(k,h-1);j>0;j--){
            Real v=r+j;
            f[j]=(v*f[j]+(h-v)*f[j-1])*inv;
        }
        f[0]*=r*inv;
        if(h<=m) continue;
        for(int j=0;j<=k;j++){
            Real v=k-j;
            if(h==m+1) o.one+=f[j];
            else if(h==m+2) o.two+=(v+1)*f[j];
            else o.three+=(v+1)*(v+2)*.5L*f[j];
        }
    }
    return o;
}

int row(int n,Real s,Real sigma,int size,const double *q,double *out){
    if(n<3 || n>maximum || !(s>0 && s<n && sigma>0)) return 1;
    const bool reflected=s>n*.5L;
    if(reflected) s=n-s;
    Real d=n-2*s, density=0, mean=0, base=0;
    Primitive low;
    if(s>1.L){
        low=primitive(n-1,s-1);
        Primitive high=primitive(n-1,s);
        density=high.one-low.one;
        if(!(density>0)) return 2;
        mean=(d*(high.two-low.two)+2*(high.three-low.three))/density;
        base=mean*low.one-d*low.two-2*low.three;
    }
    for(int j=0;j<size;j++){
        if(!(q[j]>=0. && q[j]<=1.)) return 3;
        const Real p=reflected ? 1.L-q[j] : q[j];
        Result x;
        if(p==0){
            x.n=n;
        } else if(p<1 && p<s) {
            if(s<=1.L){
                // Uniform simplex. Use the ratio p/s to avoid powers of tiny s.
                Real v=p/s;
                Real mass=std::pow(1.L-v,n-1);
                x.n=n*mass;
                x.net=.5L*std::sqrt((n-1.L)*(n+2.L)*(n+3.L))*mass*v*((n+2.L)*v-2);
            } else {
                Primitive z=primitive(n-1,s-p);
                x.n=n*(z.one-low.one)/density;
                Real b=(mean-p*(1-p))*z.one-d*z.two-2*z.three;
                x.net=n*(b-base)/(density*sigma);
            }
        }
        if(reflected) {x.n=n-x.n; x.net=-x.net;}
        if(!(x.n>=-1.e-10L && x.n<=n+1.e-10L && std::abs(x.net)<=.5L*n+1.e-8L))
            return 4;
        out[2*j]=double(x.n);
        out[2*j+1]=double(x.net);
    }
    return 0;
}
}

extern "C" int slice_response(int rows,int size,int workers,const int64_t *n,const double *s,
       const double *sigma,const double *q,double *out){
    if(rows<1 || size<1 || workers<1 || workers>8) return 5;
    int err=0;
    #pragma omp parallel for num_threads(workers) schedule(static,128) reduction(max:err)
    for(int i=0;i<rows;i++){
        if(n[i]<3 || n[i]>maximum) {err=std::max(err,1); continue;}
        err=std::max(err,row(int(n[i]),s[i],sigma[i],size,q,out+2LL*i*size));
    }
    return err;
}
