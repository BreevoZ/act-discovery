// Adjoint measurement on the compact source columns. Generate both
// families of filters once per pixel and integrate each source separately.
#include "radial.hpp"
#include "pair_polynomials.hpp"
#include <cstdint>
#include <array>

using Six=std::array<double,6>;

static inline bool set_weights(const Patch& p,double cx,double cy,double dec,double c,double phi,
                                std::vector<Six>& weights) {
    const double sd=std::sin(dec),cd=std::cos(dec);
    const double h=2*std::sin(c),h2=h*h,k=h/(2*std::tan(c)),kap=k*k;
    const double cp=std::cos(phi),sp=std::sin(phi);
    std::vector<double> sina(p.width),omc(p.width);
    for (int i=0;i<p.width;++i) {
        const double da=p.dra*(p.x0+i-cx),t=std::sin(.5*da);
        sina[i]=std::sin(da);
        omc[i]=2*t*t;
    }
    Six plus{},minus{};
    for(int j=0;j<p.height;++j) {
        const double lat=p.ddec*(p.y0+j-cy),st=std::sin(.5*lat);
        const double u=4*st*st/h2,ct=std::cos(dec+lat),v=2*ct*cd/h2,sy=std::sin(lat);
        for(int i=0;i<p.width;++i) {
            const double s=u+v*omc[i];
            if (s>=1.) continue;
            const double w=-ct*sina[i],n=sy+ct*sd*omc[i];
            const double x=(cp*w+sp*n)/h;
            Six& a=weights[j*p.width+i];
            polynomials(s,x*x,h2,kap,a.data());
            axial_polynomials(s,x*x,h2,kap,a.data()+3);
            for(int q=0;q<6;++q) {
                a[q]*=ct;
                plus[q]+=std::max(a[q],0.);
                minus[q]+=std::max(-a[q],0.);
            }
        }
    }
    for(int q=0;q<6;++q) if(!(plus[q]>0. && minus[q]>0.)) return false;
    for(Six& a:weights)
        for(int q=0;q<6;++q) a[q]/=(a[q]>0?plus[q]:minus[q]);
    return true;
}

extern "C" int project(int pairs,const double *geometry,const int64_t *offset,
                       const int64_t *index,const double *objects,int ny,int nx,
                       double dra,double ddec,double *out,int workers) {
    if (pairs<0 || workers<1 || dra>=0 || ddec<=0) return 1;
    int failed=0;
    #pragma omp parallel for schedule(dynamic,8) num_threads(workers) reduction(+:failed)
    for(int j=0;j<pairs;++j) {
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
        std::vector<Six> w(p.width*p.height);
        std::vector<double> buf(p.width);
        if (!set_weights(p,x,y,dec,c,phi,w)) {
            failed+=1;
            continue;
        }
        for(int64_t z=offset[j];z<offset[j+1];++z) {
            const double *s=objects+source_size*index[z];
            p.render(s,buf,[&](int i,int k,double v) {
                double *response=out+(z*radial_size+k)*6;
                const Six& a=w[i];
                for(int q=0;q<6;++q) response[q]+=v*a[q];
            });
        }
    }
    return failed;
}
