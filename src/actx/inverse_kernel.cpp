// Z36. Repeated projections after Bernoulli masking, integrated for both complementary halves.
// The included, content-hashed Z35 code supplies the exact same survey geometry.
#include <thin.hpp>

namespace {
constexpr int B=16;
constexpr int UNIT=NZ*NR;

template <typename Add>
int real_neighbors(int n,int m,const double *src,const double *anchors,const double *basis,
                   double inner,Add &add) {
    if(m<0||m>80000||n<0||n>120000||!(inner>0.&&inner<1.e-4)) return 31;
    std::vector<double> chi(m);
    for(int j=0;j<m;j++){
        chi[j]=src[j*NS+5];
        if(!(chi[j]>100.&&src[j*NS+4]>0.&&(j==0||chi[j]>=chi[j-1]))) return 32;
    }
    for(int i=0;i<n;i++){
        const double *a=anchors+i*NA;
        double r2=a[5]*a[5],hole=r2*inner;
        if(!(a[5]>100.&&a[6]>0.&&hole<64.&&a[7]>=0.&&a[7]<=2.&&
            std::floor(a[7])==a[7]&&a[8]>=-1.&&a[8]<m&&a[8]==std::floor(a[8]))) return 33;
        int self=int(a[8]);
        if((self>=0)!=(a[7]==0.)) return 34;
        if(self>=0){
            const double *s=src+self*NS;
            if(std::abs(s[0]-a[0])>1.e-7||std::abs(s[1]-a[1])>1.e-7||
                  std::abs(s[5]-a[5])>1.e-7) return 35;
        }
        int rc=add.begin(i,self);
        if(rc) return rc;
        double inv[3],scale[3];
        for(int k=0;k<3;k++){
            inv[k]=1./((8.+4*k)*(8.+4*k)-hole);
            scale[k]=12.*std::sqrt(5.*inv[k])*a[6]*(a[7]==0.?1.:-.5);
        }
        int lo=std::lower_bound(chi.begin(),chi.end(),a[5]-108.-1.e-8)-chi.begin();
        int hi=std::upper_bound(chi.begin(),chi.end(),a[5]+108.+1.e-8)-chi.begin();
        for(int j=lo;j<hi;j++){
            const double *v=src+j*NS;
            double sep=std::abs(a[5]-v[5]);
            if(sep>=108.||(sep>=24.&&sep<84.)) continue;
            double dx=a[2]-v[6],dy=a[3]-v[7],dz=a[4]-v[8];
            double r=r2*(dx*dx+dy*dy+dz*dz);
            if(r<hole||r>=256.) continue;
            if(j==self) return 36;
            double q[2]={};
            for(int k=0;k<3;k++){
                if(r>=(8.+4*k)*(8.+4*k)) continue;
                double t=(r-hole)*inv[k];
                double w=(1.-6.*t*(1.-t))*scale[k]*v[4]*(sep<24.?1.:-1.);
                q[0]+=w*basis[2*k];
                q[1]+=w*basis[2*k+1];
            }
            add.pair(self,j,q);
        }
        add.end(i,self);
    }
    return 0;
}

struct Cross {
    const double *sign;
    double *out;
    int begin(int,int self){return self<0?37:0;}
    void pair(int i,int j,const double *q){
        for(int k=0;k<2;k++){
            double *a=out+(2*i+k)*B,*b=out+(2*j+k)*B;
            for(int u=0;u<B;u++){
                a[u]+=q[k]*sign[j*B+u];
                b[u]+=q[k]*sign[i*B+u];
            }
        }
    }
    void end(int,int){}
};

struct Repeated {
    const Geometry &g;
    const double *src,*anchors,*edge,*coef,*sign;
    const uint8_t *mask;
    double *raw,*selected;
    Profile<2> patch;
    double fluct[2][B];

    int begin(int i,int){
        std::fill_n(fluct[0],B,0.);
        std::fill_n(fluct[1],B,0.);
        return patch.fill(g,anchors+i*NA,edge+i*NE,coef+4*NE*i,mask);
    }
    void pair(int i,int j,const double *q){
        const double *v=src+j*NS;
        double term[UNIT*2]={};
        patch.accumulate(g,j,q,v,term);
        double even[B],odd[B];
        for(int h=0;h<B;h++){
            double a=i<0?0.:sign[i*B+h],b=sign[j*B+h];
            even[h]=1.+a*b;
            odd[h]=a+b;
            fluct[0][h]+=b*q[0];
            fluct[1][h]+=b*q[1];
        }
        int z=int(v[2]);
        for(int k=0;k<NR;k++){
            int pos=UNIT+z*NR+k;
            double x=term[2*z*NR+k];
            raw[pos]+=x;
            double *c=selected+2*B*pos;
            for(int h=0;h<B;h++){
                c[h]+=even[h]*x;
                c[h+B]+=odd[h]*x;
            }
        }
    }
    void end(int i,int self){
        if(self<0) return;
        const double *v=src+self*NS;
        const double *h=anchors+i*NA+9;
        int z=int(v[2]);
        double u[2][UNIT*2]={};
        const double chord[2][2]={{1.,0.},{0.,1.}};
        for(int k=0;k<2;k++) patch.accumulate(g,self,chord[k],v,u[k]);
        for(int k=0;k<NR;k++){
            int pos=z*NR+k;
            double x=u[0][2*z*NR+k],y=u[1][2*z*NR+k];
            const double p=x*h[0]+y*h[1];
            raw[pos]+=p;
            double *c=selected+2*B*pos;
            for(int h=0;h<B;h++){
                double a=sign[self*B+h];
                double t=x*fluct[0][h]+y*fluct[1][h];
                c[h]+=p+a*t;
                c[h+B]+=a*p+t;
            }
        }
    }
};
}

extern "C" int inverse_cross(int n,int m,double inner,const double *src,const double *a,
         const double *basis,const double *sign,double *out){
    try{
        Cross v{sign,out};
        return real_neighbors(n,m,src,a,basis,inner,v);
    }catch(...){return 99;}
}

extern "C" int inverse_repeat(int n,int m,int ny,int nx,double step,double dec0,double inner,
         const double *src,const double *rings,const double *a,const double *edge,
         const double *coef,const double *basis,const double *sign,const uint8_t *mask,
         double *raw,double *out){
    try{
        Geometry g;
        int rc=g.build(m,ny,nx,step,dec0,src,rings);
        if(rc) return rc;
        Repeated v{g,src,a,edge,coef,sign,mask,raw,out};
        return real_neighbors(n,m,src,a,basis,inner,v);
    }catch(...){return 99;}
}
