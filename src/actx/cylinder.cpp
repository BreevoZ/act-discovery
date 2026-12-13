// Z26. Bounded cylinders centered at observed spectroscopic distances.
// No edge list. An ordered Cartesian cell index supplies the candidate superset.
#include <algorithm>
#include <cmath>
#include <cstdint>

extern "C" int cylinder(int n,int m,int side,int workers,int same,
     double step,double zero,double rmax,double length,double inner,
     const double *centers,const double *points,const int64_t *ptr,double *out){
    if(n<1 || m<1 || side<1 || side>400 || workers<1 || workers>8 ||
       !(step>length && rmax>0 && zero>0 && inner>=0 && length>0) ||
       ptr[0]!=0 || ptr[1LL*side*side*side]!=m) return 1;
    const double radius2=rmax*rmax;
    int err=0;
    #pragma omp parallel for num_threads(workers) schedule(static,128) reduction(max:err)
    for (int i=0;i<n;i++){
        const double *p=centers+6LL*i;
        double *q=out+9LL*i;
        const double chi=p[3],a2=inner*chi*chi;
        if (!(radius2>a2) || !(chi>0.) ||
            !(step*step>length*length+radius2*(1.+length/chi))){
            err=std::max(err,2);
            continue;
        }
        int id[3],self=0;
        for(int k=0;k<3;k++)
            id[k]=int(std::floor((p[k]*chi+zero)/step));
        const double scale=1./(radius2-a2);
        for(int a=std::max(0,id[0]-1);a<=std::min(side-1,id[0]+1);a++)
        for(int b=std::max(0,id[1]-1);b<=std::min(side-1,id[1]+1);b++){
            // Consecutive bins along the final dimension are contiguous in memory.
            int row=(a*side+b)*side,lo=row+std::max(0,id[2]-1),hi=row+std::min(side,id[2]+2);
            if(lo<0 || hi>side*side*side || lo>=hi || ptr[lo]<0 || ptr[hi]>m || ptr[lo]>ptr[hi]){
                err=std::max(err,3);
                continue;
            }
            for(int64_t j=ptr[lo];j<ptr[hi];j++){
                const double *t=points+6*j;
                const double delta=chi-t[3];
                if(std::abs(delta)>=length) continue;
                const double dx=p[0]-t[0],dy=p[1]-t[1],dz=p[2]-t[2];
                const double dist2=chi*chi*(dx*dx+dy*dy+dz*dz);
                if(same && p[4]==t[4]){
                    if(std::abs(delta)>1.e-7 || dist2>1.e-12) err=std::max(err,4);
                    self++;
                    continue;
                }
                if(dist2>=radius2) continue;
                if(dist2<a2) {
                    q[6]+=1.;
                    continue;
                }
                const double u=(dist2-a2)*scale,v=std::abs(delta)/length;
                const double du=u-q[1],dv=v-q[2];
                q[0]+=1.;
                q[1]+=du/q[0];
                q[2]+=dv/q[0];
                q[3]+=du*(u-q[1]);
                q[4]+=dv*(v-q[2]);
                q[5]+=du*(v-q[2]);
                q[7]+=(delta>0)-(delta<0);
                q[8]+=t[5];
            }
        }
        if(same && self!=1) err=std::max(err,5);
    }
    return err;
}
