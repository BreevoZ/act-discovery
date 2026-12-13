// Per-direction projected counts and redshift-association features on a unit sphere.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
double chord(const double *x,const double *y) {
    const double a=x[0]-y[0], b=x[1]-y[1], c=x[2]-y[2];
    return a*a+b*b+c*c;
}
}

extern "C" int field_pairs(int n,int m,int side,int workers,double step,
    const double *x,const double *g,const int64_t *index,const double *edge,
    const double *zb,double *out,int width) {
    if (n<=0 || m<=0 || width!=29 || workers<1 || workers>6 || side<4 || side>400 ||
        !(step>0) || !(step*step>=edge[7]) || index[0]!=0 ||
        index[int64_t(side)*side*side]!=m) return 1;
    int bad=0;
    #pragma omp parallel for schedule(dynamic,128) num_threads(workers) reduction(|:bad)
    for (int i=0;i<n;++i) {
        std::vector<const double *> in;
        const double *p=x+3LL*i;
        double *v=out+int64_t(width)*i;
        int a[3];
        for(int j=0;j<3;j++) a[j]=int((p[j]+1.)/step);
        for(int h=std::max(0,a[0]-1);h<=std::min(side-1,a[0]+1);h++)
        for(int k=std::max(0,a[1]-1);k<=std::min(side-1,a[1]+1);k++) {
            const int off=(h*side+k)*side;
            const int lo=off+std::max(0,a[2]-1), hi=off+std::min(side,a[2]+2);
            if(lo<off || lo>=hi || hi>off+side){bad=1;continue;}
            const auto stop=index[hi];
            if(index[lo]<0 || stop>m || stop<index[lo]){bad=1;continue;}
            for(int64_t u=index[lo];u<stop;u++) {
                const double *q=g+6*u;
                const double d=chord(p,q);
                if(d>=edge[7]) continue;
                int r=0;
                while(r<7 && d>=edge[r+1]) r++;
                if(r>=7){bad=1;continue;}
                v[r]+=1.;
                v[7+r]+=q[3];
                if(r>=4) continue;
                int z=0;
                while(z<6 && q[4]>=zb[z+1]) z++;
                if(z>=6 || q[4]<zb[0]){bad=1;continue;}
                if(z<5) v[17+z]+=1.;
                v[22]+=q[4];
                for(const double *t:in) {
                    const double angle=chord(q,t);
                    if(angle<edge[1]) v[14]+=2.;
                    else if(angle<edge[2]) v[15]+=2.;
                    else if(angle<edge[4]) v[16]+=2.;
                    const double dv=std::abs(q[5]-t[5]);
                    if(dv<1500.) {
                        v[23]+=2.;
                        if(dv<750.) v[24]+=2.;
                        if(angle>=edge[1]) v[28]+=2.;
                    }
                    else if(dv<3000.) v[25]+=2.;
                    else if(dv>=6000. && dv<7500.) v[26]+=2.;
                    else if(dv>=12000. && dv<13500.) v[27]+=2.;
                }
                in.push_back(q);
            }
        }
        if(!in.empty()) {
            const double norm=1./double(in.size());
            for(int j=14;j<17;j++) v[j]*=norm;
            for(int j=23;j<29;j++) v[j]*=norm;
        }
    }
    return bad;
}
