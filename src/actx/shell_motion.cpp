// Z19. All source comparisons in a cell, streaming through one target at a time.
// Source rows are grouped by observing class. Columns are unit x,y,z and chi.
#include <cmath>
#include <cstdint>
#include <algorithm>

extern "C" int shell_motion(int n,int m,int groups,int workers,
             const double *target,const double *source,const int64_t *start,
             const double *edge,double *sums,double *cov,double *usage) {
    if(n<1 || m<1 || groups<1 || groups>m || workers<1 || workers>8 ||
       start[0]!=0 || start[groups]!=m) return 1;
    double e[5];
    for(int j=0;j<5;j++) {
        if(!(edge[j]>0.) || (j && !(edge[j]>edge[j-1]))) return 2;
        e[j]=edge[j]*edge[j];
    }
    for(int i=0;i<groups;i++)
        if(start[i]>=start[i+1] || start[i]<0 || start[i+1]>m) return 3;
    #pragma omp parallel for schedule(static) num_threads(workers)
    for(int i=0;i<n;i++) {
        const double *p=target+4LL*i;
        double *row=sums+32LL*i, *v=cov+64LL*i, *u=usage+16LL*i;
        const double r2=p[3]*p[3];
        for(int g=0;g<groups;g++) {
            const double size=start[g+1]-start[g];
            // Angular tail index 4 includes all larger separations.
            int angular[5]={}, odd[5][4]={}, even[5][4]={};
            double sign[4]={}, hit[4]={};
            for(int64_t j=start[g];j<start[g+1];j++) {
                const double *q=source+4*j;
                const double x=p[0]-q[0], y=p[1]-q[1], z=p[2]-q[2];
                const double dist=(x*x+y*y+z*z)*r2;
                const int a=(dist>=e[1])+(dist>=e[2])+(dist>=e[3])+(dist>=e[4]);
                if(dist>=e[0]) angular[a]++;
                const double delta=p[3]-q[3], d=std::abs(delta);
                if(d<edge[0] || d>=edge[4]) continue;
                const int k=(d>=edge[1])+(d>=edge[2])+(d>=edge[3]);
                const int s=delta>0. ? 1:-1;
                // The permutation reference includes the full class even where
                // the angular weight vanishes. This reference never sets a score.
                sign[k]+=s;
                hit[k]++;
                if(dist<e[0]) continue;
                odd[a][k]+=s;
                even[a][k]++;
            }
            int ntot=angular[4];
            int all[4],num[4];
            std::copy(odd[4],odd[4]+4,all);
            std::copy(even[4],even[4]+4,num);
            for(int a=3;a>=0;a--) {
                ntot+=angular[a];
                if(!ntot) continue;
                const double frac=double(angular[a])/ntot;
                const double norm=angular[a]*(1.-frac);
                u[a]+=angular[a];
                u[4+a]+=norm;
                u[12+a]+=ntot;
                for(int k=0;k<4;k++) {
                    all[k]+=odd[a][k];
                    num[k]+=even[a][k];
                    u[8+a]+=even[a][k];
                    row[4*a+k]+=odd[a][k]-frac*all[k];
                    row[16+4*a+k]+=even[a][k]-frac*num[k];
                    if(size>1. && norm>0.) {
                        for(int l=0;l<4;l++)
                            v[16*a+4*k+l]+=norm*((k==l?hit[k]:0.)-sign[k]*sign[l]/size)/(size-1.);
                    }
                }
            }
        }
    }
    return 0;
}
