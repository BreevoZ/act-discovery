// Forward additive model in native ACT pixels. Integrate all fields, then
// sample small images on an azimuthal equidistant grid for visual inspection.
#include "aperture_inc.hpp"
#include <cstring>

static inline double value(const unsigned char *map,long i) {
    uint32_t u;
    std::memcpy(&u,map+4*i,4);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    u=__builtin_bswap32(u);
#endif
    float f;
    std::memcpy(&f,&u,4);
    return f*1.e6;
}

using Field=std::array<double,4>;

extern "C" int images(int n,const double *geometry,const int64_t *offset,const double *objects,
                      const unsigned char *data,int ny,int nx,double dra,double ddec,
                      int samples,const double *coords,float *out,double *contrasts,int workers) {
    if (n<1 || workers<1 || dra>=0 || ddec<=0 || samples<1) return 1;
    int failed=0;
    #pragma omp parallel for schedule(dynamic,4) num_threads(workers) reduction(+:failed)
    for(int j=0;j<n;++j) {
        const double *row=geometry+j*5;
        const double x=row[0],y=row[1],dec=row[2],c=row[3],phi=row[4];
        const double cx=std::asin(std::sin(2*c)/std::cos(dec))/std::abs(dra);
        const int x0=int(std::ceil(x-cx)),x1=int(std::floor(x+cx));
        const int y0=int(std::ceil(y-2*c/ddec)),y1=int(std::floor(y+2*c/ddec));
        const Patch p{x0,y0,x1-x0+1,y1-y0+1,nx,dra,ddec};
        if (y0<0 || y1>=ny || p.width>2048 || p.height>2048 || p.width<2 || p.height<2) {
            failed+=1;
            continue;
        }
        std::vector<Six> weights(p.width*p.height);
        if (!set_weights(p,x,y,dec,c,phi,weights)) {
            failed+=1;
            continue;
        }
        std::vector<Field> v(p.width*p.height);
        std::vector<double> buf(p.width);
        for (int64_t k=offset[j];k<offset[j+1];++k) {
            const double *s=objects+k*source_size;
            const int channel=int(s[3]);
            if(channel<1 || channel>3) {
                failed+=1;
                continue;
            }
            p.render(s,buf,[&](int i,int k,double a) {
                v[i][channel]+=a;
            });
        }
        for (int t=0;t<p.height;++t) {
            for (int u=0;u<p.width;++u) {
                const int q=t*p.width+u;
                const long pos=long(t+y0)*nx+(u+x0+nx)%nx;
                v[q][0]=value(data,pos);
                for (int i=0;i<6;++i) {
                    if(weights[q][i]==0.) continue;
                    for(int k=0;k<4;++k)
                        contrasts[(j*6+i)*4+k]+=weights[q][i]*v[q][k];
                }
            }
        }
        const double sd=std::sin(dec),cd=std::cos(dec),cp=std::cos(phi),sp=std::sin(phi);
        for (int q=0;q<samples;++q) {
            const double *a=coords+q*3;
            const double r=2*c*a[0],sr=std::sin(r),cr=std::cos(r);
            const double west=sr*(cp*a[1]-sp*a[2]),north=sr*(sp*a[1]+cp*a[2]);
            const double ra=std::atan2(-west,cd*cr-sd*north);
            const double d=std::asin(sd*cr+cd*north);
            const double xx=x-x0+ra/dra,yy=y-y0+(d-dec)/ddec;
            const int i=int(std::floor(xx)),k=int(std::floor(yy));
            if(i<0 || k<0 || i+1>=p.width || k+1>=p.height) {
                failed+=1;
                continue;
            }
            const double u=xx-i,t=yy-k;
            const int l=k*p.width+i,h=l+p.width;
            for(int m=0;m<4;++m)
                out[(j*4+m)*samples+q]=float((1-t)*((1-u)*v[l][m]+u*v[l+1][m])
                                            +t*((1-u)*v[h][m]+u*v[h+1][m]));
        }
    }
    return failed;
}
