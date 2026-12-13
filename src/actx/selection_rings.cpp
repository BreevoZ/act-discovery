// Exact spherical shell accumulation on a Cartesian grid of unit vectors.
// Each cell side exceeds the outer chord, so 27 cells contain every possible match.
#include <algorithm>
#include <cmath>
#include <cstdint>

extern "C" int annular_count(int n, int m, int rings, int side, int workers, double step,
    const double *x, const double *tracers, const int64_t *offsets, const double *edge,
    double *out) {
    if(n<=0 || m<=0 || rings<=0 || side<4 || side>512 || workers<1 || workers>6 ||
       !(step>0) || !(edge[rings]<=step*step) || offsets[0]!=0 ||
       offsets[int64_t(side)*side*side]!=m) return 1;
    int bad=0;
    #pragma omp parallel for schedule(dynamic,128) num_threads(workers) reduction(|:bad)
    for (int i=0;i<n;i++) {
        const double *p=x+3LL*i;
        int base[3];
        for (int k=0;k<3;k++) base[k]=int((p[k]+1.)/step);
        double *v=out+2LL*i*rings;
        for (int u=std::max(0,base[0]-1);u<=std::min(side-1,base[0]+1);u++)
        for (int t=std::max(0,base[1]-1);t<=std::min(side-1,base[1]+1);t++) {
            int row=(u*side+t)*side;
            int lo=row+std::max(0,base[2]-1), hi=row+std::min(side,base[2]+2);
            if(lo<row || lo>=hi || hi>row+side){bad=1;continue;}
            int64_t end=offsets[hi], start=offsets[lo];
            if(start<0 || end>m || end<start){bad=1;continue;}
            for(int64_t j=start;j<end;j++){
                const double *a=tracers+4*j;
                double dx=p[0]-a[0], dy=p[1]-a[1], dz=p[2]-a[2];
                double sq=dx*dx+dy*dy+dz*dz;
                if(sq>=edge[rings] || sq<edge[0]) continue;
                int r=0;
                while(r<rings && sq>=edge[r+1]) ++r;
                if(r>=rings){bad=1;continue;}
                v[2*r]+=a[3];
                v[2*r+1]+=1.;
            }
        }
    }
    return bad;
}
