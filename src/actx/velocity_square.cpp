// Z25. Contributions to the original signed LRG, ELG and CMASS filters.
// The two graph potentials are supplied in cycle.py's sorted radial order.
#include <algorithm>
#include <cmath>

struct Point { double x,y,z; };

inline void kernel(double squared,double *v){
    // Preserve the Z1 sequence of floating point operations.
    double b=std::exp(-squared/(2.*96.*96.));
    for(int k=0;k<3;k++){
        b*=b;
        b*=b;
        const double r=48./(1<<k);
        v[2-k]=squared<=25.*r*r ? b:0.;
    }
}

extern "C" int contributions(int n,const Point *x,const double *chi,double pivot,
           double chord,double gap,const double *potential,double *w,double *local){
    if(n<4 || pivot<=0. || gap<0. || chord<0.)return 1;
    constexpr double length[3]={12.,24.,48.};
    constexpr double weight[3]={1.,.25,.0625};
    const double factor=pivot*pivot;
    for(int i=0;i<n;i++){
        if(i && chi[i]<chi[i-1])return 2;
        for(int j=i+1;j<n;j++){
            double dx=x[i].x-x[j].x,dy=x[i].y-x[j].y,dz=x[i].z-x[j].z;
            double a=dx*dx+dy*dy+dz*dz;
            if(a<chord || a*factor>240.*240.)continue;
            double z=chi[i]-chi[j],F[3],G[3]={};
            bool radial=-z>=gap;
            kernel(a*factor,F);
            if(radial && -z<=240.)kernel(z*z,G);
            const double *u=potential+i*20,*v=potential+j*20;
            double score=0.,raw=0.;
            for(int k=0;k<3;k++){
                double r=G[k]*(z/length[k]);
                double term=radial ? r-u[6+k]+v[6+k] : 0.;
                double y=weight[k]*F[k];
                score+=y*(term-u[16+k]+v[16+k]);
                raw+=y*r;
            }
            w[static_cast<long long>(i)*n+j]=score;
            w[static_cast<long long>(j)*n+i]=-score;
            local[3*i]+=raw;
            local[3*j]-=raw;
            const double mass=std::abs(raw),power=raw*raw;
            local[3*i+1]+=mass;
            local[3*j+1]+=mass;
            local[3*i+2]+=power;
            local[3*j+2]+=power;
        }
    }
    return 0;
}
