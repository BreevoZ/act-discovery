// W2c. Sweep sorted redshift marks within one angular cell.
// An event adds the same vector to every tracer direction in one target annulus.
#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <numeric>

struct Event {
    int key,host;
    double amplitude;
};
static inline bool precedes(const Event &a,const Event &b) {return a.key<b.key;}

extern "C" int sweep(int nh,int n,int p,int draws,const double *target,const double *tracer,
                     const double *coeff,const double *weights,const int64_t *edges,
                     const double *steps,const int32_t *permutation,double lo,double hi,
                     double *results,double *covariance,double *diagnostic) {
    if(nh<1 || n<2 || p<1 || draws<0 || lo<0. || hi<=lo) return 1;
    const double inner=lo*lo,outer=hi*hi;
    std::vector<std::vector<int>> nearby(nh);
    std::vector<int> order(n);
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[tracer](int i,int j){return tracer[3LL*i+2]<tracer[3LL*j+2];});
    std::vector<Event> events;
    size_t pairs=0;
    for (int i=0;i<nh;i++) {
        const double *v=target+3LL*i;
        auto pos=std::lower_bound(order.begin(),order.end(),v[2]-hi,
                 [tracer](int k,double val){return tracer[3LL*k+2]<val;});
        for(;pos!=order.end();pos++) {
            int j=*pos;
            const double *r=tracer+3LL*j;
            const double z=r[2]-v[2];
            if(z>hi) break;
            const double x=r[0]-v[0],y=r[1]-v[1],sq=x*x+y*y+z*z;
            if(sq<inner || sq>=outer) continue;
            nearby[i].push_back(j);
        }
        pairs+=nearby[i].size();
        if(nearby[i].empty()) continue;
        for(int e=0;e<7;e++) {
            const int64_t j=edges[7LL*i+e];
            double amplitude=steps[7LL*i+e];
            if(j<0 || j>n) return 2;
            if(j<n && amplitude!=0.) events.push_back(Event{int(j),i,amplitude});
        }
    }
    // Use stable ordering for equal cut positions.
    std::stable_sort(events.begin(),events.end(),precedes);
    std::vector<double> field(n*int64_t(p)),sum(p),gram(p*p),delta(p),local(p);
    auto it=events.begin();
    for(int k=0;k<n;k++) {
        while(it!=events.end() && it->key==k) {
            const auto &neighbors=nearby[it->host];
            const double *q=coeff+int64_t(it->host)*p;
            const double amplitude=it->amplitude;
            const double count=double(neighbors.size());
            for(int r=0;r<p;r++) {delta[r]=q[r]*amplitude;local[r]=0.;sum[r]+=count*delta[r];}
            // gram = sum over angular locations of field * field transpose
            for(int j:neighbors) {
                double *u=field.data()+int64_t(j)*p;
                for(int r=0;r<p;r++) {local[r]+=u[r];u[r]+=delta[r];}
            }
            for(int r=0;r<p;r++) for(int s=0;s<=r;s++)
                gram[r*p+s]+=local[r]*delta[s]+delta[r]*(local[s]+count*delta[s]);
            it++;
        }
        double w=weights[k];
        for(int r=0;r<p;r++) {
            // Subtract the angular mean at this candidate redshift before summing.
            results[r]+=w*field[int64_t(k)*p+r];
            for(int s=0;s<=r;s++) covariance[r*p+s]+=
                w*w*(gram[r*p+s]-sum[r]*sum[s]/n)/(n-1);
        }
        for(int b=0;b<draws;b++) {
            int j=permutation[int64_t(k)*draws+b];
            if(j<0 || j>=n) return 3;
            const double *u=field.data()+int64_t(j)*p;
            double *v=results+(b+1LL)*p;
            for(int r=0;r<p;r++) v[r]+=w*u[r];
        }
    }
    for(int r=0;r<p;r++) for(int s=0;s<r;s++) covariance[s*p+r]=covariance[r*p+s];
    diagnostic[0]=pairs;
    diagnostic[1]=events.size();
    return 0;
}
