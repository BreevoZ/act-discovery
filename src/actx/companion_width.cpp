// Z12. Enumerate neighbors in six angular bins and two folded log-redshift windows.
#include <cstdint>
#include <cmath>
#include <algorithm>

extern "C" int companion_counts(int n,int m,int side,int workers,double step,
          const double *centers,const double *spec,const int64_t *index,
          const double *edge,double unit,double *out,int width) {
    if (n<=0 || m<=0 || side>400 || side<4 || workers<1 || workers>6 ||
        !(step>0.) || !(unit>0.) || !(step*step>=edge[6]) || index[0] ||
        index[int64_t(side)*side*side]!=m || width!=60) return 1;
    int bad=0;
    #pragma omp parallel for schedule(dynamic,128) num_threads(workers) reduction(|:bad)
    for (int i=0;i<n;i++) {
        const double *p=centers+5LL*i;
        double *v=out+int64_t(width)*i;
        int origin[3];
        for(int d=0;d<3;d++) origin[d]=int((1.+p[d])/step);
        int self=0;
        for(int a=std::max(origin[0]-1,0);a<=std::min(origin[0]+1,side-1);a++)
        for(int b=std::max(origin[1]-1,0);b<=std::min(origin[1]+1,side-1);b++) {
            const int row=(a*side+b)*side;
            const int u=row+std::max(0,origin[2]-1), w=row+std::min(side,origin[2]+2);
            if(u<row || w<u || w>row+side) {bad=1;continue;}
            const int64_t start=index[u],end=index[w];
            if(start<0 || start>end || end>m){bad=1;continue;}
            for(int64_t j=start;j<end;j++) {
                const double *q=spec+6*j;
                const double dx=p[0]-q[0],dy=p[1]-q[1],dz=p[2]-q[2];
                const double dist=dx*dx+dy*dy+dz*dz;
                if(dist>=edge[6]) continue;
                if(p[3]==q[3]){
                    self++;
                    if(dist>1.e-24 || std::abs(p[4]-q[4])>1.e-7) bad=2;
                    continue;
                }
                int bin=0;
                while(bin<6 && dist>=edge[bin+1]) bin++;
                if(bin>=6){bad=1;continue;}
                double *rowout=v+10*bin;
                rowout[0]+=1.;
                rowout[1]+=q[5];
                const double vel=std::abs(p[4]-q[4]);
                if(vel>=6000. || (vel>=1500. && vel<4500.)) continue;
                double *hit=rowout+(vel<1500.?2:6);
                hit[0]+=1.;
                hit[1]+=(vel<1500.?vel>=750.:vel>=5250.);
                hit[2]+=q[5];
                hit[3]+=2.*std::asin(.5*std::sqrt(dist))/unit;
            }
        }
        if(self!=1) bad=4;
    }
    return bad;
}
