// V5b. Same native point grid as the DESI counts. Include only project-owned reviewed code.
#include "lrg_shared.inc"

// output axes are center, absolute z bin, angular bin, relative z, sign,
// data or random, and harmonic band. No all-sky approximation is made in distances.
extern "C" int project(int n, const double *centers,const int64_t *offset,const Point *data,
                       const double *edges,const double *slices,const double *cuts,
                       const double *scale,const double *window,int steps,double *out,int workers) {
    if(n<1||steps<1||workers<1||edges[4]>90.) return 1;
    constexpr int B=5,NZ=7;
    double chord[B];
    for(int q=0;q<B;q++) {
        double s=2.*std::sin(.5*RAD*edges[q]/60.);
        chord[q]=s*s;
    }
    const double r=edges[B-1]/60.,inv=steps/chord[B-1];
    int failed=0;
    #pragma omp parallel for schedule(dynamic,32) num_threads(workers) reduction(+:failed)
    for(int k=0;k<n;k++) {
        auto h=centers+3LL*k;
        double a=h[0],d=h[1],z=h[2],ca=std::cos(d*RAD);
        if(std::abs(d)+r>=90.||a<0.||a>=360.||z<0.) {failed++;continue;}
        double x=std::cos(a*RAD)*ca,y=std::sin(a*RAD)*ca,v=std::sin(d*RAD);
        double dx=std::asin(std::sin(r*RAD)/ca)/RAD;
        int left=int(std::floor((a-dx)*NS)),right=int(std::floor((a+dx)*NS));
        int lo=int(std::floor((d+90.-r)*NS)),hi=int(std::floor((d+90.+r)*NS));
        if(lo<0 || hi>=NY || right-left>=NX) {failed++;continue;}
        for(int row=lo;row<=hi;row++) for(int col=left;col<=right;col++) {
            int id=row*NX+(col+NX)%NX;
            for(int64_t j=offset[id];j<offset[id+1];j++) {
                const auto &p=data[j];
                if(p.group==2) continue;
                double X=p.x-x,Y=p.y-y,Z=p.z-v;
                double sep=X*X+Y*Y+Z*Z;
                if(sep>=chord[B-1]) continue;
                int t=int(std::upper_bound(chord,chord+B,sep)-chord);
                int l=int(std::upper_bound(slices,slices+NZ+1,p.redshift)-slices)-1;
                if(l<0||l>=NZ||p.group<0||p.group>1) {failed++;continue;}
                double u=(p.redshift-z)/(1.+z);
                int s=int(std::upper_bound(cuts,cuts+3,std::abs(u))-cuts);
                auto o=out+(((((k*int64_t(NZ)+l)*B+t)*4+s)*2+int(u>=0.))*2+p.group)*2;
                double val=p.weight*scale[2*l+p.group],m=sep*inv;
                int index=std::min(steps-1,int(m));
                double f=m-index;
                auto b=window+index*2;
                o[0]+=val*(b[0]+f*(b[2]-b[0]));
                o[1]+=val*(b[1]+f*(b[3]-b[1]));
            }
        }
    }
    return failed;
}
