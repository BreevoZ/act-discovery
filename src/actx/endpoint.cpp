// Spherical pixel quadrature of perturbed endpoint profiles through I and K.
// x and y are local azimuthal equidistant coordinates divided by theta500.
// The local major axis points to the other endpoint.
#include "aperture_inc.hpp"

struct Model {
    double amplitude[3],invx[3],invy[3];
    double shift;
};

static inline Model broaden(const double *row,double shift,double shear) {
    Model a;
    const double fac=std::exp(2*shear),b=row[1];
    a.shift=shift;
    for(int i=0;i<3;++i) {
        const double s=row[2+i],x=s*fac+b,y=s/fac+b;
        a.amplitude[i]=row[5+i]/std::sqrt(x*y);
        a.invx[i]=.5/x;
        a.invy[i]=.5/y;
    }
    return a;
}

static inline void distort(double x,double y,const std::vector<Model>& models,
                           const double *profile,std::vector<double>& flux) {
    const double x2=x*x,y2=y*y;
    const Model& ref=models[0];
    // First three columns are d/dshift, d/dshear, and 1/2 d2/dshift2.
    for(int i=0;i<3;++i) {
        const double iv=2*ref.invx[i];
        const double t=.5*(x2+y2)*iv;
        if(t>34.) continue;
        const double a=ref.amplitude[i]*std::exp(-t);
        flux[0]+=a*x*iv;
        flux[1]+=a*profile[2+i]*(x2-y2)*iv*iv;
        flux[2]+=.5*a*iv*(x2*iv-1.);
        flux[3]+=a;
    }
    for(size_t j=1;j<models.size();++j) {
        const auto& v=models[j];
        const double dx=x-v.shift;
        double a=0;
        for (int i=2;i>=0;--i) {
            const double t=dx*dx*v.invx[i]+y2*v.invy[i];
            if (t>34.) break;
            a+=v.amplitude[i]*std::exp(-t);
        }
        flux[3+j]+=a;
    }
}

extern "C" int endpoints(int pairs,const double *geometry,const double *profiles,
                         int nmodels,const double *perturb,int ny,int nx,
                         double dra,double ddec,double *out,int workers) {
    if (pairs<1 || workers<1 || dra>=0 || ddec<=0 || nmodels<1) return 1;
    const int shape=nmodels+3;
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
        if (!set_weights(p,x,y,dec,c,phi,w)) {
            failed+=1;
            continue;
        }
        const double sd=std::sin(dec),cd=std::cos(dec);
        const double cp=std::cos(phi),sp=std::sin(phi),sc=std::sin(c),cc=std::cos(c);
        const double *a=profiles+j*16,*b=a+8;
        std::vector<Model> ma,mb;
        for(int k=0;k<nmodels;++k) {
            ma.push_back(broaden(a,perturb[2*k],perturb[2*k+1]));
            mb.push_back(broaden(b,perturb[2*k],perturb[2*k+1]));
        }
        std::vector<double> flux(shape);
        std::vector<double> sn(p.width),omc(p.width);
        for(int i=0;i<p.width;++i) {
            const double d=dra*(x0+i-x),q=std::sin(.5*d);
            sn[i]=std::sin(d);
            omc[i]=2*q*q;
        }
        for(int v=0;v<p.height;++v) {
            const double lat=ddec*(y0+v-y),ct=std::cos(dec+lat),sy=std::sin(lat),cy=std::cos(lat);
            for(int u=0;u<p.width;++u) {
                const Six& weights=w[v*p.width+u];
                if(weights[0]==0. && weights[1]==0. && weights[2]==0.) continue;
                const double west=-ct*sn[u],north=sy+ct*sd*omc[u];
                const double X=cp*west+sp*north,Y=cp*north-sp*west,Z=cy-ct*cd*omc[u];
                const double xa=cc*X+sc*Z,xb=-cc*X+sc*Z;
                const double ra=std::sqrt(xa*xa+Y*Y),rb=std::sqrt(xb*xb+Y*Y);
                const double fa=(ra>0.?std::asin(ra)/ra:1.)/a[0];
                const double fb=(rb>0.?std::asin(rb)/rb:1.)/b[0];
                std::fill(flux.begin(),flux.end(),0.);
                distort(xa*fa,Y*fa,ma,a,flux);
                distort(xb*fb,Y*fb,mb,b,flux);
                for(int k=0;k<shape;++k) {
                    double *target=out+(j*shape+k)*6;
                    for(int l=0;l<6;++l) target[l]+=flux[k]*weights[l];
                }
            }
        }
    }
    return failed;
}
