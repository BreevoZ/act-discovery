// Z1. Fast signed sums for four cuts and five physical Gaussian lengths.
#include <algorithm>
#include <cmath>
#include <cstdint>
struct Point { double x,y,z; };
constexpr int K=5;
constexpr double MAXSIG=96.,FIVE=5.*MAXSIG;
static constexpr double SCALE[K]={6.,12.,24.,48.,96.};

inline void gaussian(double squared,double *v){
    double g=std::exp(-squared/(2.*MAXSIG*MAXSIG));
    for(int k=K-1;k>=0;k--){
        v[k]=squared>25.*SCALE[k]*SCALE[k] ? 0. : g;
        g*=g;
        g*=g;
    }
}

extern "C" int radial_sum(int n,const double *chi,double gap,double *flux){
    if(n<3 || gap<0.) return 1;
    // chi is sorted. flux[:,0] includes all redshifts, flux[:,1] includes only allowed pairs.
    for(int i=0;i<n;i++){
        if(i && chi[i]<chi[i-1]) return 2;
        for(int j=i+1;j<n;j++){
            double d=chi[i]-chi[j];
            if(d< -FIVE) break;
            double v[K];
            gaussian(d*d,v);
            for(int k=0;k<K;k++){
                double w=(d/SCALE[k])*v[k];
                flux[(2*i)*K+k]+=w;
                flux[(2*j)*K+k]-=w;
                if(-d>=gap){
                    flux[(2*i+1)*K+k]+=w;
                    flux[(2*j+1)*K+k]-=w;
                }
            }
        }
    }
    return 0;
}

extern "C" int cycle_sum(int n,const Point *x,const double *chi,double gap,double chord,
                          double pivot,const double *potential,double *out){
    if(n<3 || gap<0. || pivot<=0. || chord<0.) return 1;
    constexpr int p=9;
    const double factor=pivot*pivot;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double dx=x[i].x-x[j].x,dy=x[i].y-x[j].y,dz=x[i].z-x[j].z;
        double a=dx*dx+dy*dy+dz*dz;
        if(a*factor>FIVE*FIVE) continue;
        double z=chi[i]-chi[j];
        double f[K],g[K]={};
        gaussian(a*factor,f);
        if(std::abs(z)<=FIVE) gaussian(z*z,g);
        bool angular=a>=chord,radial=std::abs(z)>=gap;
        const double *q=potential+i*4*K,*r=potential+j*4*K;
        double both=0.,fulltheta=0.,fullchi=0.,direct=0.;
        for(int k=0;k<K;k++){
            double u=g[k]*(z/SCALE[k]);
            double cut=radial ? u-q[K+k]+r[K+k] : 0.;
            double primary=angular ? f[k]*(cut-q[3*K+k]+r[3*K+k]) : 0.;
            out[i*p+k]+=primary;
            out[j*p+k]-=primary;
            if(k==0 || k==4) continue;
            double multiplier=k==1 ? 1. : (k==2 ? .25 : .0625);
            double v=multiplier*f[k];
            double all=u-q[k]+r[k];
            both+=v*all;
            fulltheta+=v*cut;
            if(angular) fullchi+=v*(all-q[2*K+k]+r[2*K+k]);
            if(angular && radial) direct+=v*u;
        }
        double other[4]={fulltheta,fullchi,both,direct};
        for(int k=0;k<4;k++){
            out[i*p+K+k]+=other[k];
            out[j*p+K+k]-=other[k];
        }
    }
    return 0;
}
