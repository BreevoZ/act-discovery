// Reuse the spherical cap geometry across a series of exact longitude offsets.
// Two radii on a single binary mask. The second radius is optionally limited to nearby offsets.
#include <cmath>
#include <algorithm>
#include <cstdint>
extern "C" int shifts(int n,int ns,int more,int ny,int nx,const uint16_t *prefix,const double *pos,
             const int32_t *offset,double r0,double r1,double step,uint8_t *out,int workers){
    if(n<1||ns<1||ns>64||more<1||more>ns||ny<10||nx<10||r0<=0.||r1<r0||step<=0.) return 1;
    double r[]={r0,r1};
    #pragma omp parallel for schedule(dynamic,256) num_threads(workers)
    for(int i=0;i<n;i++){
        double x=pos[3*i],y=pos[3*i+1],dec=pos[3*i+2],cd=std::cos(dec);
        uint8_t *keep=out+int64_t(i)*ns;
        for(int f=0;f<2;f++){
            int m=f==0?ns:more;
            if(y<r[f]/step || y+r[f]/step>ny-1) break;
            uint8_t bit=f+1;
            for(int l=0;l<m;l++) if(keep[l]==f) keep[l]=bit;
            double a=std::sin(r[f]*.5); a*=a;
            int j0=int(std::ceil(y-r[f]/step)),j1=int(std::floor(y+r[f]/step));
            for(int j=j0;j<=j1;j++){
                const uint16_t *p=prefix+int64_t(j)*(nx+1);
                double off=(j-y)*step,s=std::sin(.5*off),v=(a-s*s)/(cd*std::cos(dec+off));
                if(v<0.) continue;
                double w=2.*std::asin(std::sqrt(v))/step;
                int left=int(std::ceil(x-w)),right=int(std::floor(x+w))+1;
                if(left>=right) continue;
                int any=0;
                for(int l=0;l<m;l++){
                    if(keep[l]!=bit) continue;
                    int u=left-offset[l],t=right-offset[l];
                    if(u<0){ u+=nx; t+=nx; }
                    if(u>=nx){ u-=nx; t-=nx; }
                    const bool bad=t>nx ? p[u]!=p[nx] || p[t-nx] : p[t]!=p[u];
                    if(bad) keep[l]=f;
                    else any=1;
                }
                if(!any) break;
            }
        }
    }
    return 0;
}

