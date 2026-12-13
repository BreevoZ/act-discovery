// Z16. Exact intersections of ascending lists. No retained quartet array.
#include <algorithm>
#include <cstdint>
#include <cmath>

namespace {
using I = int32_t;
constexpr int a[6] = {0,0,0,2,1,1}, b[6] = {1,2,3,3,3,2};
constexpr int stats = 10; // W, U, V, grid U,V,WY, exact W,U,V,WY

inline double band(double x, double lo, double hi, bool grid) {
    double r=std::abs(x);
    if(r<lo || r>hi) return 0.;
    double w=1.;
    if(grid && (r==lo || r==hi)) w=0.5;
    else if(r==hi) w=0.;
    return std::copysign(w,x);
}

inline void accumulate(const I* row,const double* p,int nvel,const I* bin,
        const double* val,const double* center,const double* win,
        double* out,double* grad) {
    // Continuous v, aperture Y. Centered kernels use the grid version.
    double y[4],u[4],al[4],be[4],gv[4];
    I ix[4];
    for(int k=0;k<4;k++) {
        const int i=row[k];
        y[k]=val[2*i+1]; u[k]=val[2*i];
        ix[k]=bin[i]; gv[k]=ix[k]*win[2];
        al[k]=center[ix[k]]; be[k]=center[nvel+ix[k]];
    }
    const double mean=.25*(y[0]+y[1]+y[2]+y[3]);
    double h[6],d[6],exact[6],g[6];
    for(int e=0;e<6;e++) {
        const int i=a[e],j=b[e];
        exact[e]=band(u[i]-u[j],win[0],win[1],false);
        g[e]=band(gv[i]-gv[j],win[0],win[1],true);
        h[e]=g[e]-al[i]+al[j];
        d[e]=.5*((y[i]+y[j])*g[e]-y[i]*al[i]+y[j]*al[j]-be[i]+be[j]);
    }
    // For split 01|23 both 02*13 and 03*12 enter positively.
    // For 02|13 take 01*23 minus 03*12. For 03|12 reverse 01*23 and 02*13.
    const double c[3]={p[1]-p[2],p[0]-p[2],p[0]-p[1]};
    for(int m=0;m<3;m++) {
        double w=(1.-p[m])*std::abs(g[m]*g[m+3]);
        double we=(1.-p[m])*std::abs(exact[m]*exact[m+3]);
        out[0]+=w; out[5]+=w*mean;
        out[6]+=we; out[9]+=we*mean;
        if(!c[m]) continue;
        out[1]+=c[m]*h[m]*h[m+3];
        out[2]+=.5*c[m]*(d[m]*h[m+3]+h[m]*d[m+3]);
        double s=c[m]*g[m]*g[m+3];
        double se=c[m]*exact[m]*exact[m+3];
        out[3]+=s; out[4]+=mean*s;
        out[7]+=se; out[8]+=mean*se;
        // First derivatives of U and V w.r.t. alpha=Gq and beta=Gq_y.
        for(int e=m;e<6;e+=3) {
            const int other=2*m+3-e;
            const double sU=c[m]*h[other], sd=.5*c[m]*d[other];
            const int i=a[e],j=b[e],ii=ix[i],jj=ix[j];
            grad[ii]-=sU;
            grad[jj]+=sU;
            grad[nvel+ii]-=sd+.25*y[i]*sU;
            grad[nvel+jj]+=sd+.25*y[j]*sU;
            grad[2*nvel+ii]-=.25*sU;
            grad[2*nvel+jj]+=.25*sU;
        }
    }
}
}

// n objects. CSR arrays off, col with increasing neighbors greater than row.
// Edge squared angular chord/arcmin^2 and half-open angular bin already checked.
extern "C" int project_quartets(I n,I nang,I nw,I nband,I nv,
        const I* off,const I* col,const I* gid,const double* r2,const double* weight,
        const I* bin,const double* val,const double* center,const double* win,
        double* angular,double* out,double* grad,double* count) {
    if(n<0 || n>1000000 || nang<1 || nang>64 || nw<1 || nw>6 ||
       nv<1 || nv>5000 || nband<0 || nband>4 || off[0]) return 1;
    for(int i=0;i<n;i++) {
        if(off[i]>off[i+1] || (nband && (bin[i]<0 || bin[i]>=nv))) return 2;
        for(int e=off[i];e<off[i+1];e++) {
            if(col[e]<=i || col[e]>=n || gid[e]<0 || gid[e]>=nang ||
               (e>off[i] && col[e-1]>=col[e])) return 3;
        }
    }
    int64_t total=0,ties=0;
    for(int i=0;i<n;i++) for(int ij=off[i];ij<off[i+1];ij++) {
        const int j=col[ij];
        int jk=off[j];
        for(int ik=ij+1;ik<off[i+1] && jk<off[j+1];ik++) {
            const int k=col[ik];
            while(jk<off[j+1] && col[jk]<k) ++jk;
            if(jk==off[j+1] || col[jk]!=k) continue;
            int jl=jk+1,kl=off[k];
            for(int il=ik+1;il<off[i+1];il++) {
                const int l=col[il];
                while(jl<off[j+1] && col[jl]<l) ++jl;
                while(kl<off[k+1] && col[kl]<l) ++kl;
                if(jl==off[j+1] || kl==off[k+1]) break;
                if(col[jl]!=l || col[kl]!=l) continue;
                const I row[4]={i,j,k,l};
                const int e[6]={ij,ik,il,kl,jl,jk};
                const double cost[3]={r2[ij]+r2[kl],r2[ik]+r2[jl],r2[il]+r2[jk]};
                const double lim=std::min({cost[0],cost[1],cost[2]})+1.e-10;
                int num=(cost[0]<=lim)+(cost[1]<=lim)+(cost[2]<=lim);
                double p[3];
                ++total; ties+=(num>1);
                for(int m=0;m<3;m++) p[m]=(cost[m]<=lim)?1./num:0.;
                for(int f=0;f<nw;f++) {
                    double w=weight[i*nw+f]*weight[j*nw+f]*weight[k*nw+f]*weight[l*nw+f];
                    double* t=angular+f*nang*nang;
                    for(int m=0;m<3;m++) {
                        const int r=gid[e[m]],s=gid[e[m+3]];
                        double v=.5*w*(3.*p[m]-1.);
                        t[r*nang+s]+=v; t[s*nang+r]+=v;
                    }
                    count[2+f]+=w;
                }
                for(int h=0;h<nband;h++)
                    accumulate(row,p,nv,bin,val,center+h*2*nv,win+h*3,
                               out+h*stats,grad+h*3*nv);
            }
        }
    }
    count[0]=double(total);
    count[1]=double(ties);
    return 0;
}
