// Transpose of velocity_aperture's normalized disk-minus-annulus integral.
// No wrapping in these padded local charts. One call per chart in a Python thread pool.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
extern "C" int scatter(int n,int nr,int src,int ng,int width,const double *geo,const double *rad,
                       const double *nodes,const double *weights,const double *score,double step,double *images){
    if(n<=0 || nr<1 || nr>8 || ng<1 || width<16 || step<=0. || src<1 || src>12) return 1;
    constexpr int extent=96;
    double disk[2][extent*extent];
    const int64_t area=int64_t(width)*width;
    for(int h=0;h<n;h++){
        double x=geo[3*h],y=geo[3*h+1],dec=geo[3*h+2],cd=std::cos(dec);
        for(int k=0;k<nr;k++){
            double r=rad[k+nr],dx=std::asin(std::sin(r)/cd)/step;
            int i0=int(std::floor(x-dx))-1,i1=int(std::ceil(x+dx))+1,w=i1-i0+1;
            int j0=int(std::floor(y-r/step)),j1=int(std::ceil(y+r/step)),height=j1-j0+1;
            if(i0<0 || j0<0 || i1>=width || j1>=width || w<1 || w>=extent || height<1 || height>=extent)
                return 2;
            double center=x-i0+.5;
            double total[2]={};
            for(int a=0;a<2;a++){
                double R=rad[k+a*nr],sinr=std::sin(.5*R),hav=sinr*sinr;
                for(int j=j0;j<=j1;j++){
                    // Difference array for the transpose of the longitude prefix.
                    double row[extent+2]={};
                    double low=(j-.5-y)*step,lo=std::max(low,-R),hi=std::min(low+step,R);
                    if(lo<hi){
                        double half=(hi-lo)*.5,mid=(hi+lo)*.5;
                        for(int g=0;g<ng;g++){
                            double off=mid+half*nodes[g],cs=std::cos(dec+off),s=std::sin(.5*off);
                            double span=2.*std::asin(std::sqrt(std::max(0.,(hav-s*s)/(cd*cs))))/step;
                            double u=center-span,t=center+span,wt=cs*half*weights[g]*step;
                            if(u<0. || t>=w) return 3;
                            int il=int(u),ir=int(t);
                            total[a]+=wt*(t-u);
                            row[il]+=wt*(1.-(u-il));
                            row[il+1]+=wt*(u-il);
                            row[ir]-=wt*(1.-(t-ir));
                            row[ir+1]-=wt*(t-ir);
                        }
                    }
                    double accum=0.;
                    for(int i=0;i<w;i++) disk[a][(j-j0)*w+i]=(accum+=row[i]);
                }
            }
            if(!(total[1]>total[0] && total[0]>0.)) return 4;
            double inv=1./(total[1]-total[0]),both=1./total[0]+inv;
            for(int j=j0;j<=j1;j++){
                int off=(j-j0)*w;
                int64_t p=int64_t(j)*width+i0;
                for(int i=0;i<w;i++){
                    double mass=disk[0][off+i]*both-disk[1][off+i]*inv;
                    for(int f=0;f<src;f++) images[(f*nr+k)*area+p+i]+=mass*score[h*src+f];
                }
            }
        }
    }
    return 0;
}

// Real part of conj(a)*b. Distribute to adjacent uniformly-spaced multipole nodes.
// Nyquist multiplicities and Parseval normalization are provided in norm.
extern "C" int products(int n,int na,int nb,int bands,const double *x,const double *norm,
                        const double *a,const double *b,double *result){
    if(n<=0 || na<1 || nb<1 || bands<2) return 1;
    for(int i=0;i<na;i++){
        for(int j=0;j<nb;j++){
            const double *u=a+int64_t(2)*n*i,*v=b+int64_t(2)*n*j;
            double *c=result+(i*nb+j)*bands;
            for(int k=0;k<n;k++){
                int t=int(x[k]);
                if(t<0 || t>=bands-1) return 2;
                double y=(u[2*k]*v[2*k]+u[2*k+1]*v[2*k+1])*norm[k];
                double z=(x[k]-t)*y;
                c[t]+=y-z;
                c[t+1]+=z;
            }
        }
    }
    return 0;
}

