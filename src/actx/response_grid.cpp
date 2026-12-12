// W4a. Separate histograms on both possible-pair spaces. No observed joint histogram is used.
#include <algorithm>
#include <cmath>
#include <cstdint>

struct Source {
    double x,y,z,t,w0,w1,a0,a1;
};

extern "C" int window_grid(int n,int m,int same,int ntheta,int ns,int offset,int nt,int dt,int ds,
                           const Source *x,const Source *y,const double *limits,
                           const double *radial,const double *coef,
                           int64_t *deg,double *mass) {
    if(n<4 || m<4 || (same && m!=n) || ns<=0 || nt<=0 || dt<1 || ds<1 ||
       ntheta<1 || offset<0 || ntheta>2000) return 1;
    for(int i=0;i<n;i++){
        const Source &p=x[i];
        for(int j=same ? i+1 : 0;j<m;j++){
            const Source &q=y[j];
            const double a=p.x-q.x,b=p.y-q.y,c=p.z-q.z;
            const double d=a*a+b*b+c*c;
            if(d>=limits[0]){
                const int h=int(std::upper_bound(limits,limits+ntheta,d)-limits)-1;
                deg[int64_t(i)*ntheta+h]++;
                deg[int64_t(j+(same ? 0 : n))*ntheta+h]++;
            }
            // Include pairs independently of whether the same angular edge was allowed.
            const double g=std::abs(q.t-p.t);
            if(g<radial[0]) continue;
            const int k=(g>=radial[1])+(g>=radial[2])+(g>=radial[3]);
            const int t=int((q.t+p.t)*(.5*dt))-offset;
            int s=int(g*ds);
            if(s<0 || s>=ns || t<0 || t>=nt) return 2;
            if(!same && p.t>q.t) s+=ns;
            const int64_t r=2*(int64_t(s)*nt+t);
            mass[r]+=p.w0*q.w0*(coef[2*k]-p.a0-q.a0);
            mass[r+1]+=p.w1*q.w1*(coef[2*k+1]-p.a1-q.a1);
        }
    }
    return 0;
}

