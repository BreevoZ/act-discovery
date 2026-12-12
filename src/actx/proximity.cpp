// W3e. Joint distribution of angular and log(1+z) separations and weighted endpoint degrees.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
struct Point {
    double x,y,z,logz,u,v;
};

extern "C" int proximity(int n,int m,int same,int bins,int cuts,const Point *a,
     const Point *b,const double *theta,const double *delta,double min_z,
     int64_t *degree,double *other,double *hist) {
    if(n<4 || m<4 || (same && n!=m) || bins<1 || cuts<1) return 1;
    // A broad radial band can include almost all of a large sky cell. Compensate
    // the histogram sum before subtracting the two endpoint terms.
    std::vector<double> error(2*int64_t(bins)*(cuts+1),0.);
    for(int i=0;i<n;i++){
        const auto &p=a[i];
        const int64_t r=int64_t(i)*bins;
        for(int j=(same ? i+1 : 0);j<m;j++){
            const auto &q=b[j];
            double x=p.x-q.x,y=p.y-q.y,z=p.z-q.z;
            double d=x*x+y*y+z*z;
            if(d<theta[0]) continue;
            int t=d>=theta[bins-1] ? bins-1 :
                   int(std::upper_bound(theta,theta+bins,d)-theta)-1;
            if(t<0 || t>=bins) return 2;
            const int64_t s=(int64_t(j)+(same?0:n))*bins;
            degree[r+t]++;
            degree[s+t]++;
            other[(r+t)*2]+=q.u;
            other[(r+t)*2+1]+=q.v;
            other[(s+t)*2]+=p.u;
            other[(s+t)*2+1]+=p.v;
            const double gap=std::abs(q.logz-p.logz);
            if(min_z>0. && gap>=min_z) {
                double *restrict_sum=other+int64_t(same ? n : n+m)*bins*2;
                restrict_sum[(r+t)*2]+=q.u;
                restrict_sum[(r+t)*2+1]+=q.v;
                restrict_sum[(s+t)*2]+=p.u;
                restrict_sum[(s+t)*2+1]+=p.v;
            }
            int h=int(std::upper_bound(delta,delta+cuts,gap)-delta);
            const int64_t k=2*(int64_t(t)*(cuts+1)+h);
            const double du=p.u*q.u-error[k],dv=p.v*q.v-error[k+1];
            const double su=hist[k]+du,sv=hist[k+1]+dv;
            error[k]=(su-hist[k])-du;
            error[k+1]=(sv-hist[k+1])-dv;
            hist[k]=su;
            hist[k+1]=sv;
        }
    }
    return 0;
}
