// Conditional signed angular moments for the Z19 primary proxy. Inside 12 omitted.
// Return m, sum W, sum W^2 at each class, radial sub-bin and sign (plus first).
#include <cstdint>
#include <cmath>
extern "C" int shell_balance(int n,int m,int ng,int workers,const double *t,const double *s,
        const int64_t *start,const double *edge,const double *weight,double *out){
    if(n<=0 || m<=0 || ng<=0 || ng>m || ng>128 || workers<1 || workers>6 ||
        start[0] || start[ng]!=m) return 1;
    for(int h=0;h<ng;h++)
        if(start[h]<0 || start[h]>=start[h+1] || start[h+1]>m) return 2;
    for(int i=0;i<9;i++){
        if(!(edge[i]>0.) || (i && !(edge[i]>edge[i-1]))) return 3;
    }
    const double lo=edge[2]*edge[2],a=edge[4]*edge[4],b=edge[6]*edge[6],c=edge[8]*edge[8];
    #pragma omp parallel for schedule(static) num_threads(workers)
    for(int i=0;i<n;i++){
        const double *p=t+4LL*i, chi2=p[3]*p[3];
        for(int h=0;h<ng;h++){
            int ang[4]={}, count[4][8][2]={};
            for(int64_t j=start[h];j<start[h+1];j++){
                const double *u=s+4*j;
                const double x=p[0]-u[0], y=p[1]-u[1], z=p[2]-u[2];
                const double r=chi2*(x*x+y*y+z*z);
                if(r<lo) continue;
                const int g=(r>=a)+(r>=b)+(r>=c);
                ++ang[g];
                const double delta=p[3]-u[3], d=std::abs(delta);
                if(d<edge[0] || d>=edge[8]) continue;
                const int k=(d>=edge[1])+(d>=edge[2])+(d>=edge[3])+(d>=edge[4])+
                            (d>=edge[5])+(d>=edge[6])+(d>=edge[7]);
                ++count[g][k][delta<0.];
            }
            double f[3];
            int tail=ang[3];
            for(int g=2;g>=0;g--){
                tail+=ang[g];
                f[g]=tail ? double(ang[g])/tail:0.;
            }
            double *v=out+48LL*(int64_t(i)*ng+h);
            for(int k=0;k<8;k++){
                double mean=0.;
                for(int g=0;g<4;g++){
                    const double w=g<3 ? weight[4*(g+1)+k/2]:0.;
                    if(g<3) mean+=f[g]*w;
                    const double l=w-mean;
                    for(int sign=0;sign<2;sign++){
                        double *value=v+6*k+3*sign;
                        const double size=count[g][k][sign];
                        value[0]+=size;
                        value[1]+=size*l;
                        value[2]+=size*l*l;
                    }
                }
            }
        }
    }
    return 0;
}
