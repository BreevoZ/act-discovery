// Z35. Linear fluctuations from real neighbors in independent Bernoulli masks.
// Input positions and signs have the same ordering by ascending chi.
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" int thin_colors(int n,int m,int draws,double chord2,
    const double *anchor,const double *source,const double *sign,const double *basis,double *out){
    if(n<0||m<0||n>120000||m>80000||draws<1||draws>64||!(chord2>0.)) return 1;
    try{
        std::vector<double> chi(m);
        for(int j=0;j<m;j++){
            const double *v=source+9*j;
            chi[j]=v[5];
            if(!(v[4]>0.&&v[5]>100.&&(j==0||chi[j]>=chi[j-1]))) return 2;
            for(int k=0;k<draws;k++) if(std::abs(sign[draws*j+k])!=1.) return 3;
        }
        for(int i=0;i<n;i++){
            const double *a=anchor+11*i;
            const double r2=a[5]*a[5];
            const double hole=chord2*r2;
            if(!(a[5]>100.&&a[6]>0.&&hole<64.&&
                (a[7]==0.||a[7]==1.||a[7]==2.))) return 4;
            double inv[3],scale[3];
            for(int k=0;k<3;k++){
                inv[k]=1./((8.+4*k)*(8.+4*k)-hole);
                scale[k]=12.*std::sqrt(5.*inv[k])*a[6]*(a[7]==0.?1.:-.5);
            }
            int lo=std::lower_bound(chi.begin(),chi.end(),a[5]-108.-1.e-8)-chi.begin();
            int hi=std::upper_bound(chi.begin(),chi.end(),a[5]+108.+1.e-8)-chi.begin();
            double *x=out+2*draws*i,*y=x+draws;
            for(int j=lo;j<hi;j++){
                const double *b=source+9*j;
                double diff=std::abs(a[5]-chi[j]);
                if(diff>=108.||(diff>=24.&&diff<84.)) continue;
                double dx=a[2]-b[6],dy=a[3]-b[7],dz=a[4]-b[8];
                double v=r2*(dx*dx+dy*dy+dz*dz);
                if(v<hole||v>=256.) continue;
                if(a[8]==j) return 5;
                double h0=0.,h1=0.;
                for(int k=0;k<3;k++){
                    if(v>=(8.+4*k)*(8.+4*k)) continue;
                    double u=(v-hole)*inv[k];
                    double t=(diff<24.?1.:-1.)*scale[k]*b[4]*(1.+6.*u*(u-1.));
                    h0+=t*basis[2*k];
                    h1+=t*basis[2*k+1];
                }
                const double *w=sign+draws*j;
                for(int l=0;l<draws;l++){
                    x[l]+=h0*w[l];
                    y[l]+=h1*w[l];
                }
            }
        }
    }catch(...){return 6;}
    return 0;
}
