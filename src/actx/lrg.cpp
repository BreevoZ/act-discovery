// Q. Direct spherical counts in rings of fixed angle and signed redshift intervals.
// Grid cells bound each search. They have no role in pair membership.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

constexpr double RAD=3.14159265358979323846/180;
constexpr int NS=4;
constexpr int NX=360*NS;
constexpr int NY=180*NS;
constexpr int NG=3;
constexpr int NV=5;
struct Point {
    double x,y,z,redshift,weight,uniform;
    int group,deep;
};
static inline int cell(double a,double d) {
    return int(a*NS)+NX*int((d+90.)*NS);
}

extern "C" int prepare(int n,const double *rows,int64_t *offset,Point *data,int workers) {
    if(n<1||workers<1) return 1;
    std::vector<int64_t> current(NX*NY);
    for(int i=0;i<n;i++) {
        auto r=rows+7LL*i;
        int c=cell(r[0],r[1]);
        if(c<0 || c>=NX*NY || r[5]<0 || r[5]>=NG) return 2;
        offset[c+1]++;
    }
    for(int j=0;j<NX*NY;j++) {
        offset[j+1]+=offset[j];
        current[j]=offset[j];
    }
    // At most tens of millions of rows fit safely into 32-bit source indices.
    std::vector<int> order(n);
    for(int i=0;i<n;i++) {
        auto r=rows+7LL*i;
        auto p=current[cell(r[0],r[1])]++;
        order[p]=i;
    }
    #pragma omp parallel for schedule(static) num_threads(workers)
    for(int i=0;i<n;i++) {
        auto r=rows+7LL*order[i];
        double a=r[0]*RAD,d=r[1]*RAD;
        data[i]={std::cos(a)*std::cos(d),std::sin(a)*std::cos(d),std::sin(d),
                 r[2],r[3],r[6],int(r[5]),int(r[4]>=3.)};
    }
    return 0;
}
static_assert(sizeof(Point)==56,"Unexpected record padding");

extern "C" int accumulate(int n,const double *centers,const int64_t *offset,const Point *data,
                          int bins,const double *edges,int nb,const double *cuts,double *output,int workers) {
    if(n<1 || workers<1 || bins<1 || edges[bins-1]>90. || nb<1) return 1;
    std::vector<double> chord(bins);
    for(int i=0;i<bins;i++) {
        double a=2*std::sin(.5*edges[i]*RAD/60.);
        chord[i]=a*a;
    }
    double r=edges[bins-1]/60.;
    int failed=0;
    #pragma omp parallel for schedule(dynamic,32) num_threads(workers) reduction(+:failed)
    for(int k=0;k<n;k++) {
        auto center=centers+3LL*k;
        double a=center[0],d=center[1],z=center[2],ca=std::cos(d*RAD);
        if(std::abs(d)+r>=90. || a<0. || a>=360.) {failed++;continue;}
        double x=std::cos(a*RAD)*ca,y=std::sin(a*RAD)*ca,v=std::sin(d*RAD);
        double dx=std::asin(std::sin(r*RAD)/ca)/RAD;
        int left=int(std::floor((a-dx)*NS)),right=int(std::floor((a+dx)*NS));
        int lo=int(std::floor((d+90.-r)*NS)),hi=int(std::floor((d+90.+r)*NS));
        if(lo<0 || hi>=NY || right-left>=NX) {failed++;continue;}
        for(int row=lo;row<=hi;row++) for(int col=left;col<=right;col++) {
            int id=row*NX+(col+NX)%NX;
            for(int64_t j=offset[id];j<offset[id+1];j++) {
                const auto &p=data[j];
                double X=p.x-x,Y=p.y-y,Z=p.z-v;
                double sep=X*X+Y*Y+Z*Z;
                if(sep>=chord.back()) continue;
                int t=int(std::upper_bound(chord.begin(),chord.end(),sep)-chord.begin());
                double u=(p.redshift-z)/(1.+z);
                int s=int(std::upper_bound(cuts,cuts+nb,std::abs(u))-cuts);
                int sign=int(u>=0.);
                auto h=output+(((k*int64_t(NG)+p.group)*bins+t)*(2*nb+2)+2*s+sign)*NV;
                h[0]+=1.;
                h[1]+=p.weight;
                h[2]+=p.weight*p.weight;
                h[3]+=p.deep*p.weight;
                h[4]+=p.uniform;
            }
        }
    }
    return failed;
}
