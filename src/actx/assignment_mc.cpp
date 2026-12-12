// Host CPU implementation with a fixed summation order per vertex, also used as a check on GPU.
#include <algorithm>
#include <cmath>
#include <cstdint>
struct Sky {double x,y,z;};
extern "C" int prepare(int n,int m,const Sky *x,const int64_t *classid,const double *theta,
        uint8_t *edge,int64_t *degree,int64_t *count){
    if(n<4 || m<=0 || m>255 || n>21000) return 1;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        double a=x[i].x-x[j].x,b=x[i].y-x[j].y,c=x[i].z-x[j].z;
        double d=a*a+b*b+c*c;
        int code=d>=theta[m-1] ? m : int(std::upper_bound(theta,theta+m,d)-theta);
        edge[i*n+j]=code;
        if(code){
            int k=code-1;
            degree[i*m+k]++;
            degree[j*m+k]++;
            count[(classid[i]+classid[j])*m+k]++;
        }
    }
    return 0;
}

extern "C" int evaluate(int n,int reps,int workers,
    const uint8_t *edge,const double *amp,const double *u,
    const double *b,const double *cut,const double *c,const double *z,double *out){
    if(n<4 || n>21000 || reps<=0 || reps>1000 || workers<1 || workers>10) return 1;
    #pragma omp parallel for schedule(dynamic,16) num_threads(workers)
    for(int i=0;i<n;i++){
        for(int r=0;r<reps;r++) out[2*(i*reps+r)]=out[2*(i*reps+r)+1]=0.;
        const double w0=u[3*i],w1=u[3*i+1],kind=u[3*i+2];
        for(int j=i+1;j<n;j++){
            int code=edge[i*n+j];
            if(!code) continue;
            int k=2*(code-1);
            double val0=(amp[k]-w0)-u[3*j];
            double val1=((amp[k+1]-w1)-u[3*j+1])+(kind!=u[3*j+2] ? b[0] : 0.);
            #pragma omp simd
            for(int r=0;r<reps;r++){
                int a=2*(i*reps+r);
                int p=2*(j*reps+r);
                double d=std::abs(z[a]-z[p]);
                if(d<cut[0]) continue;
                int index=(d>=cut[1])+(d>=cut[2])+(d>=cut[3]);
                double weight=(c[index]-z[a+1])-z[p+1];
                out[a]+=val0*weight;
                out[a+1]+=val1*weight;
            }
        }
    }
    return 0;
}
