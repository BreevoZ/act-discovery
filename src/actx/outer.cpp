// First-order compensated sky test with endpoint-dependent cutouts.
#include "radial.hpp"
#include <cstdint>
#include <array>
#include <cstring>
using Six=std::array<double,6>;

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

struct Gate {
    double y,grad;
    Gate(double l,double start,double end) {
        const double t=std::min(1.,std::max(0.,(l-start)/(end-start)));
        y=t*t*t*(10.+t*(-15.+6.*t));
        grad=30.*t*t*(1.-t)*(1.-t)/(end-start);
    }
};

static inline double chord(double c,double f) {
    const double v=std::sin(c*f)/std::sin(c);
    return v*v;
}

static inline double cdf(double x) {
    return .5*std::erfc(-x/std::sqrt(2.));
}

extern "C" int outer(int n,const double *geometry,const int64_t *offset,const int64_t *index,
                     const double *objects,const unsigned char *y1,const unsigned char *y2,
                     const unsigned char *T,int ny,int nx,double dra,double ddec,
                     double *output,double *projected,int workers) {
    if(n<1 || workers<1 || dra>=0 || ddec<=0) return 1;
    int failed=0;
    #pragma omp parallel for schedule(dynamic,6) num_threads(workers) reduction(+:failed)
    for(int j=0;j<n;++j) {
        const double *row=geometry+7*j;
        const double x0=row[0],y0=row[1],dec=row[2],c=row[3],phi=row[4];
        const double h=2*std::sin(c),h2=h*h,b=std::cos(c);
        const double ca=std::cos(dec),sa=std::sin(dec),cp=std::cos(phi),sp=std::sin(phi);
        const double radius=std::asin(std::sin(2*c)/ca)/std::abs(dra);
        const int i0=int(std::ceil(x0-radius)),i1=int(std::floor(x0+radius));
        const int j0=int(std::ceil(y0-2*c/ddec)),j1=int(std::floor(y0+2*c/ddec));
        const Patch p{i0,j0,i1-i0+1,j1-j0+1,nx,dra,ddec};
        if(j0<0 || j1>=ny || p.width>2048 || p.height>2048 || p.width<2 || p.height<2) {
            failed+=1;
            continue;
        }
        double left[3],right[3];
        const double finish=chord(c,.48);
        for(int k=0;k<3;++k) {
            left[k]=chord(c,(1.+.5*k)*row[5]);
            right[k]=chord(c,(1.+.5*k)*row[6]);
        }
        std::vector<double> sn(p.width),cm(p.width);
        for(int u=0;u<p.width;++u) {
            const double da=dra*(i0+u-x0),f=std::sin(.5*da);
            sn[u]=std::sin(da);
            cm[u]=2*f*f;
        }
        std::vector<Six> weights(p.width*p.height);
        Six plus{},minus{};
        for(int v=0;v<p.height;++v) {
            const double lat=ddec*(j0+v-y0),ct=std::cos(dec+lat),sq=std::sin(.5*lat);
            const double st=std::sin(lat),s0=4*sq*sq/h2,s1=2*ca*ct/h2;
            for(int u=0;u<p.width;++u) {
                const double s=s0+s1*cm[u];
                if(s>=1.) continue;
                const double west=-ct*sn[u],north=st+ct*sa*cm[u];
                const double x=(cp*west+sp*north)/h,y=(cp*north-sp*west)/h;
                const double w=std::max(0.,s-.25*h2*s*s-x*x),z=1-.5*h2*s;
                const double g=1.-s,G=g*g*g*g*g,D=-5*g*g*g*g;
                const double K=(z*z+4*b*b*(w-x*x)-h2*w)*G+4*w*z*D+(80./3.)*w*w*g*g*g;
                const double l=.5/(1+b)+b*s+x,r=.5/(1+b)+b*s-x;
                const double A=2*b*(1.5*w*(z+2*b*x)*G+w*w*D)/.75;
                const double B=2*b*(1.5*w*(z-2*b*x)*G+w*w*D)/.75;
                const double C=4*b*b*w*w*G/.75;
                Six& a=weights[v*p.width+u];
                a[0]=K;
                for(int k=0;k<3;++k) {
                    const Gate U(l,left[k],finish),V(r,right[k],finish);
                    a[k+1]=K*U.y*V.y+A*U.grad*V.y+B*U.y*V.grad+C*U.grad*V.grad;
                }
                a[4]=(l>=left[1] && r>=right[1])?K:0.;
                a[5]=a[2]*y;
                for(int q=0;q<6;++q) {
                    a[q]*=ct;
                    plus[q]+=std::max(a[q],0.);
                    minus[q]+=std::max(-a[q],0.);
                }
            }
        }
        const double beam=(1.6*std::acos(-1.)/10800.)/(std::sqrt(8*std::log(2.))*2*c);
        const double sigma=std::hypot(.10,beam);
        for(int v=0;v<p.height;++v) {
            const double lat=ddec*(j0+v-y0),ct=std::cos(dec+lat),st=std::sin(lat);
            for(int u=0;u<p.width;++u) {
                Six& a=weights[v*p.width+u];
                if(a[0]==0. && a[2]==0. && a[1]==0. && a[3]==0.) continue;
                const double west=-ct*sn[u],north=st+ct*sa*cm[u],rho=std::hypot(west,north);
                const double eq=(rho>0.?std::asin(rho)/rho:1.)/(2*c);
                const double x=(cp*west+sp*north)*eq,y=(cp*north-sp*west)*eq;
                const double signal=.10/sigma*std::exp(-.5*y*y/(sigma*sigma))*
                                    (cdf((x+.5)/beam)-cdf((x-.5)/beam));
                const long i=long(j0+v)*nx+(i0+u+nx)%nx;
                const double flux[4]={1.e6*val(y1,i),1.e6*val(y2,i),val(T,i),signal};
                for(int q=0;q<6;++q) {
                    a[q]/=(a[q]>0?plus[q]:minus[q]);
                    for(int m=0;m<4;++m) output[(j*6+q)*4+m]+=a[q]*flux[m];
                }
            }
        }
        std::vector<double> buf(p.width);
        for(int64_t k=offset[j];k<offset[j+1];++k) {
            p.render(objects+index[k]*source_size,buf,[&](int i,int comp,double a) {
                double *r=projected+(3*k+comp)*6;
                for(int q=0;q<6;++q) r[q]+=a*weights[i][q];
            });
        }
        for(int q=0;q<6;++q) if(!(plus[q]>0 && minus[q]>0)) failed+=1;
    }
    return failed;
}
