// Exact angular annuli and narrow line-offset histograms. One output per geographic group.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr int NL=4, NS=10, NR=5, NB=16;
constexpr int NC=2+NL*(NB+NS);
inline void add(double *p, double w, double mark, double sign=1.) {
    p[0]+=sign*w; p[1]+=sign*w*mark;
    p[2]+=sign; p[3]+=sign*mark;
}
}

extern "C" int line_pairs(int n,int m,int groups,int side,int workers,int nc,
        double step,double low,double high,const double *targets,const double *reference,
        const int64_t *starts,const int64_t *offsets,const double *sq,
        const double *line,const double *dv,const double *shifts,double *out) {
    if(n<1 || m<1 || groups<1 || side<4 || side>512 || workers<1 || workers>6 ||
        nc!=NC || !(step>0.) || !(sq[NR]<=step*step) || starts[0] || starts[groups]!=n ||
        offsets[0] || offsets[int64_t(side)*side*side]!=m || low>=high) return 1;
    int bad=0;
    #pragma omp parallel for schedule(dynamic,1) num_threads(workers) reduction(|:bad)
    for (int g=0;g<groups;++g) {
        if (starts[g]<0 || starts[g]>=starts[g+1] || starts[g+1]>n) {bad=1;continue;}
        double *row=out+int64_t(g)*NR*NC*4;
        for (int64_t h=starts[g];h<starts[g+1];++h) {
            const double *p=targets+5*h;
            int base[3];
            for (int k=0;k<3;++k) base[k]=int((1.+p[k])/step);
            double center[NL];
            bool accept[NL],ok[NL][NS];
            for (int r=0;r<NL;++r) {
                center[r]=p[3]-line[r];
                accept[r]=center[r]>low+2050. && center[r]<high-2050.;
                for (int t=0;t<NS;++t)
                    ok[r][t]=center[r]-shifts[t]>low+2050. && center[r]-shifts[t]<high-2050.;
            }
            for (int i=std::max(0,base[0]-1);i<=std::min(side-1,base[0]+1);i++)
            for (int j=std::max(0,base[1]-1);j<=std::min(side-1,base[1]+1);j++) {
                int a=(i*side+j)*side;
                int l=a+std::max(0,base[2]-1),u=a+std::min(side,base[2]+2);
                if(l<a || l>=u || u>a+side){bad=1;continue;}
                int64_t begin=offsets[l],end=offsets[u];
                if(begin<0 || end<begin || end>m){bad=1;continue;}
                for(int64_t k=begin;k<end;++k){
                    const double *f=reference+5*k;
                    const double dx=p[0]-f[0],dy=p[1]-f[1],dz=p[2]-f[2];
                    double d=dx*dx+dy*dy+dz*dz;
                    if (d>=sq[NR]) continue;
                    int shell=0;
                    while (shell+1<NR && d>=sq[shell+1]) shell++;
                    double *q=row+shell*NC*4;
                    add(q,f[4],p[4]);
                    bool near=false;
                    for(int r=0;r<NL;++r){
                        const double v=center[r]-f[3];
                        if(std::abs(v)>=22200.) continue;
                        if(std::abs(v)<3000.) near=true;
                        double *z=q+(2+r*(NB+NS))*4;
                        if(accept[r] && std::abs(v)<2050.){
                            int t=0;
                            while (t+1<NB && (v<0. ? v>dv[t+1] : v>=dv[t+1])) ++t;
                            add(z+4*t,f[4],p[4]);
                        }
                        for(int t=0;t<NS;++t){
                            if(!ok[r][t]) continue;
                            const double w=std::abs(v-shifts[t]);
                            if(w<800.) add(z+4*(NB+t),f[4],p[4]);
                            if(w>=1250. && w<2050.) add(z+4*(NB+t),f[4],p[4],-1.);
                        }
                    }
                    if(near) add(q+4,f[4],p[4]);
                }
            }
        }
    }
    return bad;
}
