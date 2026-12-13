// Z27b. Diagnostic bins with one row for each center, no edge storage.
#include <algorithm>
#include <cstdint>
#include <cmath>

extern "C" int cylinder_bands(int n,int m,int side,int workers,double step,double zero,
   double radius,double length,double inner,const double *target,const double *src,
   const int64_t *ptr,double *out){
    if(n<=0 || m<=0 || workers<1 || workers>8 || !(radius>0 && length>0 && inner>0)
       || side<=0 || side>400 || ptr[0]!=0 || ptr[1LL*side*side*side]!=m) return 1;
    int failed=0;
    #pragma omp parallel for num_threads(workers) schedule(static,128) reduction(max:failed)
    for(int i=0;i<n;i++){
        const double *p=target+6LL*i;
        double *r=out+16LL*i;
        double chi=p[3],amin=inner*chi*chi,dr=radius*radius-amin;
        if(!(chi>0 && dr>0 && step*step>length*length+1.2*radius*radius*(1.+length/chi))){
            failed=std::max(failed,2); continue;
        }
        int cell[3];
        for(int j=0;j<3;j++) cell[j]=int(std::floor((p[j]*chi+zero)/step));
        int self=0;
        for(int a=cell[0]-1;a<=cell[0]+1;a++)
        for(int b=cell[1]-1;b<=cell[1]+1;b++)
        for(int h=cell[2]-1;h<=cell[2]+1;h++){
            if(a<0 || b<0 || h<0 || a>=side || b>=side || h>=side) continue;
            int idx=(a*side+b)*side+h;
            if(ptr[idx]<0 || ptr[idx+1]>m || ptr[idx]>ptr[idx+1]){
                failed=std::max(failed,3); continue;
            }
            for(int64_t j=ptr[idx];j<ptr[idx+1];j++){
                const double *q=src+6*j;
                if(!(std::abs(chi-q[3])<length)) continue;
                double x=p[0]-q[0],y=p[1]-q[1],z=p[2]-q[2];
                double b2=chi*chi*(x*x+y*y+z*z);
                if(p[4]==q[4]){
                    if(b2>1.e-12 || std::abs(chi-q[3])>1.e-7) failed=std::max(failed,4);
                    self++; continue;
                }
                if(b2<amin) {r[0]+=1.;continue;}
                double u=(b2-amin)/dr;
                if(u>=1.2) continue;
                int bin=1+int(10.*u);
                if(bin<1 || bin>12){failed=std::max(failed,5);continue;}
                r[bin]+=1.;
                if(bin<=10){r[13]+=u;r[14]+=u*u;r[15]+=q[5];}
            }
        }
        if(self!=1) failed=std::max(failed,6);
    }
    return failed;
}
