// W. Within-cell annular counts. Tracer ranges are bounded by declination in the caller.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

struct VectorZ { double x,y,z,redshift; };

extern "C" int conditional(int n,int m,const VectorZ *targets,const VectorZ *objects,
                           const int64_t *range,int ntheta,const double *angles,int nu,
                           const double *cuts,int nw,const double *weights,double *counts,int workers) {
    if(n<1 || m<1 || ntheta<1 || nu<1 || nw<1 || workers<1) return 1;
    std::vector<double> chord(ntheta);
    for (int j=0;j<ntheta;j++) {
        const double w=2.*std::sin(angles[j]/2.);
        chord[j]=w*w;
    }
    int failed=0;
    #pragma omp parallel for schedule(dynamic,24) num_threads(workers) reduction(+:failed)
    for(int i=0;i<n;i++) {
        int64_t start=range[2LL*i],stop=range[2LL*i+1];
        if(start<0 || start>stop || stop>m) {failed++;continue;}
        const auto &t=targets[i];
        for (int64_t k=start;k<stop;k++) {
            const auto &o=objects[k];
            const double x=o.x-t.x,y=o.y-t.y,z=o.z-t.z;
            double d=x*x+y*y+z*z;
            if(d>=chord.back()) continue;
            int j=int(std::upper_bound(chord.begin(),chord.end(),d)-chord.begin());
            int side=o.redshift>=t.redshift,b=0;
            // Closed at the lower edge of |u|. The positive side includes u = 0.
            if(side) {
                while (b<nu && o.redshift>=t.redshift+cuts[b]*(1.+t.redshift)) b++;
            } else {
                while (b<nu && o.redshift<=t.redshift-cuts[b]*(1.+t.redshift)) b++;
            }
            int64_t index=((int64_t(i)*ntheta+j)*(nu+1)+b)*2+side;
            for(int w=0;w<nw;w++) counts[index*nw+w]+=weights[k*nw+w];
        }
    }
    return failed;
}
