// W4c. Stream all disjoint class, angular, and allowed radial edge totals.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
struct Star { double x,y,z; };
struct Mark { double t,a; };

struct Sum {
    double value=0.,rem=0.;
    void add(double x){
        double y=x-rem,v=value+y;
        rem=(v-value)-y;
        value=v;
    }
};

extern "C" int class_grid(int n,int bins,int nc,int ncode,int reps,const Star *xyz,
      const double *theta,const int64_t *label,const Mark *spec,const double *edge,
      const double *coef,const double *t,
      int64_t *degree,int64_t *counts,double *hist,double *pattern,double *injection) {
    if(n<5 || bins<1 || nc<1 || ncode<1 || reps<1) return 1;
    std::vector<int64_t> index(nc);
    std::vector<Sum> Z(reps*bins),F(int64_t(reps)*nc*ncode);
    Sum response;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double x=xyz[i].x-xyz[j].x,y=xyz[i].y-xyz[j].y,z=xyz[i].z-xyz[j].z;
        double d=x*x+y*y+z*z;
        int k=d>=theta[bins-1] ? bins-1 :
              int(std::upper_bound(theta,theta+bins,d)-theta)-1;
        if(k>=0){
            degree[int64_t(i)*bins+k]++;
            degree[int64_t(j)*bins+k]++;
        }
        for(int h=0;h<nc;h++){
            int64_t a=label[int64_t(i)*nc+h],b=label[int64_t(j)*nc+h];
            if(a>b) std::swap(a,b);
            int64_t code=a+b*(b+1)/2;
            if(code>=ncode || code<0) return 2;
            index[h]=int64_t(h)*ncode+code;
            if(k>=0) counts[index[h]*bins+k]++;
        }
        for(int r=0;r<reps;r++){
            const Mark &a=spec[int64_t(i)*reps+r],&b=spec[int64_t(j)*reps+r];
            double s=std::abs(a.t-b.t);
            if(s<edge[0]) continue;
            int l=(s>=edge[1])+(s>=edge[2])+(s>=edge[3]);
            double value=coef[l]-a.a-b.a;
            if(k>=0) Z[r*bins+k].add(value);
            for(int h=0;h<nc;h++) F[int64_t(r)*nc*ncode+index[h]].add(value);
            if(r==0) response.add(value*t[i]*t[j]);
        }
    }
    for(size_t i=0;i<Z.size();i++) hist[i]=Z[i].value;
    for(size_t i=0;i<F.size();i++) pattern[i]=F[i].value;
    injection[0]=response.value;
    return 0;
}

