// W4d. Statistics on jittered cells. All amplitudes and spherical separations are double.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
struct Source { double x,y,z,t,a; };

inline int angle(const Source &p,const Source &q,const double *theta,int m){
    double x=p.x-q.x,y=p.y-q.y,z=p.z-q.z,d=x*x+y*y+z*z;
    return d>=theta[m-1] ? m-1 : int(std::upper_bound(theta,theta+m,d)-theta)-1;
}
inline double radial(const Source &p,const Source &q,const double *cut,const double *c){
    double d=std::abs(p.t-q.t);
    return d<cut[0] ? 0. : c[(d>=cut[1])+(d>=cut[2])+(d>=cut[3])]-p.a-q.a;
}
extern "C" int slab_moments(int n,int m,const Source *x,const double *theta,const double *cut,
                    const double *c,int64_t *D,double *hist){
    if(n<4 || m<1) return 1;
    std::vector<double> debt(m,0.);
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        int b=angle(x[i],x[j],theta,m);
        if(b<0) continue;
        D[int64_t(i)*m+b]++;
        D[int64_t(j)*m+b]++;
        double s=radial(x[i],x[j],cut,c)-debt[b],v=hist[b]+s;
        debt[b]=(v-hist[b])-s;
        hist[b]=v;
    }
    return 0;
}

extern "C" int slab_grid(int n,int m,int nx,int ny,int nz,int p,const Source *x,const double *theta,
                const double *cut,const double *c,const int64_t *xcell,
                const double *coef,const double *a,double *H,double *L){
    if(n<4 || m<1 || p<1 || nx<=0 || ny<=0 || nz<=0) return 1;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        int64_t r=std::abs(xcell[i*3]-xcell[j*3]);
        int64_t s=std::abs(xcell[i*3+1]-xcell[j*3+1]);
        int64_t t=std::abs(xcell[i*3+2]-xcell[j*3+2]);
        if(r>=nx || s>=ny || t>=nz) return 2;
        L[t]+=radial(x[i],x[j],cut,c);
        int b=angle(x[i],x[j],theta,m);
        if(b<0) continue;
        for(int j0=0;j0<p;j0++) H[(r*ny+s)*p+j0]+=coef[b*p+j0]-a[i*p+j0]-a[j*p+j0];
    }
    return 0;
}
