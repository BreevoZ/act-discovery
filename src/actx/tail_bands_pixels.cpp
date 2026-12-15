// Two independent smooth windows on the same native sphere.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace {
inline double read_be(const uint8_t* p,int64_t k) {
    p+=4*k;
    const uint32_t v=uint32_t(p[0])<<24 | uint32_t(p[1])<<16 | uint32_t(p[2])<<8 | uint32_t(p[3]);
    float x;
    static_assert(sizeof(x)==sizeof(v));
    std::memcpy(&x,&v,4);
    return x;
}
}

extern "C" int tail_bands_pixels(int n,int ny,int nx,int steps,int threads,
    const double* xyz,const double* table,const uint8_t* a,const uint8_t* b,
    const uint8_t* c,const uint8_t* d,double* out) {
    if(!(n>0 && ny>=68 && ny<=10320 && nx>=96 && nx<=43200 &&
         steps>=1 && steps<=(1<<22) && threads>0 && threads<=6)) return 1;
    const double step=std::acos(-1.)/21600.,edge=std::sin(15.*step),h=edge*edge;
    int bad=0;
    #pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
    for(int k=0;k<n;k++) {
        const double* p=xyz+3LL*k;
        const double x=p[0],y=p[1],lat=p[2];
        if(!(x>=0. && x<nx && y>=32. && y<=ny-34. && std::abs(lat)<.62)) {
            bad=1; continue;
        }
        const int j0=std::round(y),i0=std::round(x);
        const double co=std::cos(lat);
        double u[81];
        int cols[81];
        for(int i=0;i<81;i++) {
            const int col=i0+i-40;
            cols[i]=(col+nx)%nx;
            const double s=std::sin((col-x)*step*.5);
            u[i]=co*s*s;
        }
        double sums[2][2][5]={};
        int count=0;
        for(int j=j0-31;j<=j0+31;j++) {
            const double off=(j-y)*step,area=std::cos(lat+off),v=std::sin(off*.5);
            for(int i=0;i<81;i++) {
                const double dist=v*v+area*u[i];
                if(dist>h) continue;
                const int64_t idx=int64_t(j)*nx+cols[i];
                count++;
                const double t=steps*(dist/h);
                const int id=std::min(int(t),steps-1);
                const double left=t-id,right=1.-left;
                const double p0=right*right*(1.+2.*left),q0=left*right*right;
                const double p1=left*left*(1.+2.*right),q1=-right*left*left;
                const double* tab=table+4LL*id;
                const double values[]={1.,read_be(a,idx),read_be(b,idx),read_be(c,idx),read_be(d,idx)};
                for(int r=0;r<2;r++,tab+=2) {
                    const double w=area*(p0*tab[0]+q0*tab[1]+p1*tab[4]+q1*tab[5]);
                    double* z=sums[r][w<0.];
                    for(int l=0;l<5;l++) z[l]+=std::abs(w)*values[l];
                }
            }
        }
        double* result=out+9LL*k;
        for(int r=0;r<2;r++) {
            const double* pos=sums[r][0];
            const double* neg=sums[r][1];
            if(!(pos[0]>0. && neg[0]>0.)) {bad=1; continue;}
            for(int l=0;l<4;l++) result[4*r+l]=pos[l+1]/pos[0]-neg[l+1]/neg[0];
        }
        result[8]=count;
    }
    return bad ? 2 : 0;
}
