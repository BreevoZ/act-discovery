// Z10. Count each spectrum once per matched row, then collect its group multiplicities.
// The six rows of each moment block are five centered products and the naive diagonal.
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

extern "C" int grouped_pairs(int n,int m,int ng,int side,int workers,int draws,
            double step, const double *targets,const double *ref,
            const int8_t *signs,const int64_t *offset,const int64_t *start,
            const double *sq,double *counts,double *mom) {
    if(n<1 || m<1 || ng<1 || side<4 || side>512 || workers<1 || workers>6 ||
       draws<1 || draws>64 || !(step>0.) || !(sq[5]<=step*step) ||
       offset[0] || offset[int64_t(side)*side*side]!=m || start[0] || start[ng]!=n)
        return 1;
    int bad=0;
    #pragma omp parallel num_threads(workers) reduction(|:bad)
    {
        std::vector<std::array<int,5>> seen(m,std::array<int,5>{});
        std::vector<int> list;
        #pragma omp for schedule(dynamic,16)
        for (int g=0;g<ng;++g) {
            const int64_t a=start[g],b=start[g+1];
            if(a<0 || a>=b || b>n){bad=1;continue;}
            list.clear();
            for(int64_t i=a;i<b;++i){
                const double *p=targets+3*i;
                int base[3];
                for(int h=0;h<3;++h) base[h]=int((1.+p[h])/step);
                for(int u=std::max(0,base[0]-1);u<=std::min(side-1,base[0]+1);++u)
                for(int v=std::max(0,base[1]-1);v<=std::min(side-1,base[1]+1);++v){
                    int row=(u*side+v)*side;
                    int lo=row+std::max(0,base[2]-1),hi=row+std::min(side,base[2]+2);
                    if(lo<row || lo>=hi || hi>row+side){bad=1;continue;}
                    int64_t first=offset[lo],last=offset[hi];
                    if(first<0 || first>last || last>m){bad=1;continue;}
                    for(int64_t j=first;j<last;++j){
                        const double *q=ref+4*j;
                        const double x=p[0]-q[0], y=p[1]-q[1], z=p[2]-q[2];
                        double d=x*x+y*y+z*z;
                        if(d>=sq[5]) continue;
                        int k=0;
                        while(k<4 && d>=sq[k+1]) ++k;
                        auto &s=seen[j];
                        if(s[0]+s[1]+s[2]+s[3]+s[4]==0) list.push_back(int(j));
                        ++s[k];
                        double *vout=counts+(5*i+k)*(draws+1);
                        vout[0]+=q[3];
                        const int8_t *sign=signs+j*draws;
                        #pragma omp simd
                        for(int h=0;h<draws;++h)
                            vout[h+1]+=q[3]*sign[h];
                    }
                }
            }
            double *out=mom+30LL*g;
            for(int j:list){
                auto &s=seen[j];
                double w=ref[4LL*j+3];
                for(int k=0;k<5;++k){
                    if(!s[k]) continue;
                    const double v=w*w*s[k];
                    out[25+k]+=v;
                    for(int h=0;h<5;++h)
                        out[5*k+h]+=v*((k==h ? 1. : 0.)-double(s[h])/double(b-a));
                }
                s.fill(0);
            }
        }
    }
    return bad;
}
