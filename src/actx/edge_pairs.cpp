// W3c. Count all distinct angular pairs within one geographic cell.
// Single threaded. The caller schedules a bounded number of cells simultaneously.
#include <algorithm>
#include <cstdint>
#include <cmath>

struct Position {double x,y,z;};

extern "C" int edge_pairs(int n,int m,int a,int within,int t,int bins,
    const Position *x,const Position *y,const double *mark,const double *other,
    const double *edges,const int64_t *ptr,const int64_t *columns,const double *local,
    const double *mean1,const double *mean2,const double *diag,
    int64_t *degree,double *stats) {
    if(n<=3 || m<=3 || t<=0 || a<=0 || bins<=0 || edges[0]!=0. ||
       (within!=0 && within!=1) || (within && n!=m)) return 1;
    double trace=0.;
    if(within) for(int i=0;i<n;i++) trace+=diag[i];
    const double factor=within ? 2. : 1.;
    for(int i=0;i<n;i++){
        int64_t k=ptr[i],end=ptr[i+1];
        auto *row=degree+int64_t(i)*bins;
        auto *u=mark+int64_t(i)*a*2;
        int start=within ? i+1 : 0;
        while(k<end && columns[k]<start) k++;
        for(int j=start;j<m;j++){
            double dx=x[i].x-y[j].x,dy=x[i].y-y[j].y,dz=x[i].z-y[j].z;
            double d=dx*dx+dy*dy+dz*dz;
            int b=d>=edges[bins-1] ? bins-1 :
                int(std::upper_bound(edges,edges+bins,d)-edges)-1;
            if (b<0 || b>=bins) return 2;
            row[b]+=1;
            degree[(int64_t(j)+(within ? 0 : n))*bins+b]+=1;
            double h=0.;
            if(k<end && columns[k]==j) h=local[k++]/t;
            h-=mean1[i]*mean2[j];
            if(within) h+=(diag[i]+diag[j]-trace/(n-1.))/(n-2.);
            h*=factor;
            auto *v=other+int64_t(j)*a*2;
            double s=0.,r=0.;
            for(int c=0;c<a;c++) {
                s+=u[c]*v[c];
                r+=u[c+a]*v[c+a];
            }
            auto *z=stats+4*b;
            z[0]+=s;
            z[1]+=r;
            z[2]+=h;
            z[3]+=h*s;
        }
        if(k!=end) return 3;
    }
    return 0;
}
