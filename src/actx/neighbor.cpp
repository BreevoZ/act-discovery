// M. Equal-distance anchors with normalized native CAR smoothing. Analytic
// Gaussian predictions, optional discrete reference on precisely the same pixels.
#include "radial.hpp"
#include <cstdint>
#include <cstring>

static inline double val(const unsigned char *map,long i) {
    uint32_t u;
    std::memcpy(&u,map+4*i,4);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    u=__builtin_bswap32(u);
#endif
    float f;
    std::memcpy(&f,&u,4);
    return f;
}

// Input order (pair, target, azimuth, xyz), output (pair, target, harmonic cut, map).
// Individual source contributions (source occurrence, target, harmonic cut, basis).
extern "C" int anchors(int n,const double *geo,const int64_t *offset,const int64_t *index,
                       const double *sources,const unsigned char *y1,const unsigned char *y2,
                       const unsigned char *T,int ny,int nx,double dra,double ddec,
                       double sigma,const double *weights,double *output,double *projected,
                       int discrete,int workers) {
    if(n<1 || workers<1 || dra>=0 || ddec<=0 || sigma<=0) return 1;
    const double r=5.5*sigma,inv=.5/(sigma*sigma);
    int failed=0;
    #pragma omp parallel for schedule(dynamic,8) num_threads(workers) reduction(+:failed)
    for(int h=0;h<n;++h) {
        std::vector<double> buf,ap;
        for(int a=0;a<2;++a) for(int b=0;b<8;++b) {
            const double *g=geo+((2*h+a)*8+b)*3;
            const double x=g[0],y=g[1],d=g[2],cd=std::cos(d);
            const double dx=std::asin(std::sin(r)/cd)/std::abs(dra);
            const int i0=int(std::ceil(x-dx)),i1=int(std::floor(x+dx));
            const int j0=int(std::ceil(y-r/ddec)),j1=int(std::floor(y+r/ddec));
            const Patch p{i0,j0,i1-i0+1,j1-j0+1,nx,dra,ddec};
            if(j0<0 || j1>=ny || p.width>512 || p.height>512 || p.width<2 || p.height<2) {
                failed+=1;
                continue;
            }
            const double w[2]={weights[b],weights[8+b]};
            buf.resize(p.width);
            if(discrete) ap.assign(p.width*p.height,0.);
            double normal=0.,sum[3]={};
            const double filter[11]={x,y,d,0.,0.,0.,1.,1.e90,1.e90,inv,r};
            p.render(filter,buf,[&](int pos,int k,double ampl) {
                if(k!=2) return;
                const int j=j0+pos/p.width,i=i0+pos%p.width;
                const long px=long(j)*nx+(i+nx)%nx;
                const double s=ampl*std::cos(d+ddec*(j-y));
                if(discrete) ap[pos]=s;
                normal+=s;
                sum[0]+=s*val(y1,px);
                sum[1]+=s*val(y2,px);
                sum[2]+=s*val(T,px);
            });
            if(!(normal>0.)) {
                failed+=1;
                continue;
            }
            for(int f=0;f<2;++f) for(int m=0;m<3;++m)
                output[((2*h+a)*2+f)*3+m]+=w[f]*sum[m]*(m<2?1.e6:1.)/normal;
            for(auto i=offset[h];i<offset[h+1];++i) {
                const double *s=sources+source_size*index[i];
                const double dy=s[2]-d,limit=s[10]+r;
                if(std::abs(dy)>limit) continue;
                const double v=std::sin(.5*dy),u=std::sin(.5*dra*(s[0]-x));
                const double hav=v*v+cd*std::cos(s[2])*u*u;
                if(hav>.25*limit*limit) continue;
                double proj[3]={};
                if(discrete) {
                    p.render(s,buf,[&](int pos,int k,double ampl) {proj[k]+=ap[pos]*ampl/normal;});
                } else {
                    const double rr=4*std::pow(std::asin(std::sqrt(hav)),2);
                    for(int k=2;k>=0;--k) {
                        const double scale=inv/(inv+s[7+k]);
                        const double exponent=rr*s[7+k]*scale;
                        if(exponent>max_log) break;
                        proj[k]=s[4+k]*scale*std::exp(-exponent);
                    }
                }
                for(int f=0;f<2;++f) for(int k=0;k<3;++k)
                    projected[((i*2+a)*2+f)*3+k]+=w[f]*proj[k];
            }
        }
    }
    return failed;
}
