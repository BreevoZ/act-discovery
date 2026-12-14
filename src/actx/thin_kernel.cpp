// Z35. Exact intersections of masked aperture weights and spherical source rings.
// Horizontal boundaries use the original strict CAR pixel-center convention.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <new>
#include <vector>

namespace {
constexpr int NR=11, NZ=4, NQ=2, NA=11, NS=9, NE=16;
struct Strip {int y0,y1,offset;};
struct Span {int16_t x0,x1;};
struct Geometry {
    int ny,nx;
    double step,d0;
    std::vector<Strip> rings;
    std::vector<Span> spans;
    std::vector<double> cd;

    int build(int n,int rows,int cols,double delta,double dec0,const double *src,const double *edge){
        if(n<0||n>80000||rows<1||cols<1||rows>2048||cols>2048||
           !(delta>1.e-4&&delta<.001&&std::abs(dec0)<1.25&&std::abs(dec0+rows*delta)<1.25))
            return 1;
        ny=rows;nx=cols;step=delta;d0=dec0;
        for(int y=0;y<ny;y++) cd.push_back(std::cos(d0+step*y));
        double radius[NR];
        for(int k=0;k<NR;k++){
            if(!(edge[k]>0.&&edge[k]<.0001&&(k==0||edge[k]>edge[k-1]))) return 2;
            radius[k]=2.*std::asin(std::sqrt(edge[k]))/step;
        }
        rings.resize(NR*n);
        spans.reserve(750LL*n);
        for(int i=0;i<n;i++){
            const double *v=src+i*NS;
            const double x=v[0], y=v[1],d=d0+y*step;
            if(!(std::abs(x)<10000.&&std::abs(y)<10000.&&std::abs(d)<1.3&&
                v[2]>=0.&&v[2]<NZ&&std::floor(v[2])==v[2]&&v[4]>0.&&v[5]>100.&&
                (i==0||v[5]>=src[(i-1)*NS+5]))) return 3;
            const double cc=std::cos(d);
            for(int k=0;k<NR;k++){
                int y0=std::max(0,int(std::floor(y-radius[k]))+1);
                int y1=std::min(ny,int(std::ceil(y+radius[k])));
                if(spans.size()>120000000ULL) return 4;
                rings[i*NR+k]={y0,y1,int(spans.size())};
                for(int row=y0;row<y1;row++){
                    double u=std::sin(.5*(row-y)*step);
                    double z=(edge[k]-u*u)*(1./(cc*cd[row]));
                    int l=0,r=0;
                    if(z>0.){
                        double a=2.*std::asin(std::sqrt(z))/step;
                        l=std::clamp(int(std::floor(x-a))+1,0,nx);
                        r=std::clamp(int(std::ceil(x+a)),0,nx);
                    }
                    spans.push_back({int16_t(l),int16_t(r)});
                }
            }
        }
        return 0;
    }
};

// Integral of up to 32 full-patch maps in each ring around every input source.
int aperture(const Geometry &g,int ns,int nf,const double *maps,double *out){
    if(nf<1||nf>32) return 5;
    std::size_t stride=std::size_t(g.nx+1)*nf;
    std::vector<double> data(stride*g.ny);
    for(int y=0;y<g.ny;y++){
        double *v=data.data()+y*stride;
        const double *f=maps+std::size_t(y)*g.nx*nf;
        for(int k=0;k<g.nx*nf;k++) v[k+nf]=v[k]+f[k];
    }
    for(int i=0;i<ns;i++){
        double last[32]={};
        for(int k=0;k<NR;k++){
            const Strip &s=g.rings[i*NR+k];
            double u[32]={};
            for(int y=s.y0;y<s.y1;y++){
                auto span=g.spans[s.offset+y-s.y0];
                const double *left=data.data()+y*stride+span.x0*nf;
                const double *right=data.data()+y*stride+span.x1*nf;
                for(int t=0;t<nf;t++) u[t]+=right[t]-left[t];
            }
            for(int t=0;t<nf;t++){
                out[(i*NR+k)*nf+t]=u[t]-last[t];
                last[t]=u[t];
            }
        }
    }
    return 0;
}

template<int NW> struct Profile {
    using Cell=std::array<double,NW>;
    std::vector<Cell> prefix;
    int y0,y1,x0,x1,stride;

    int fill(const Geometry &g,const double *a,const double *edge,const double *coef,
              const uint8_t *mask){
        const double x=(a[0]+.5)-.5,y=(a[1]+.5)-.5,d=g.d0+y*g.step;
        if(!(x>=0.&&x<g.nx&&y>=0.&&y<g.ny&&edge[NE-1]>0.&&edge[NE-1]<.0005)) return 6;
        const double cc=std::cos(d);
        double radius=2.*std::asin(std::sqrt(edge[NE-1]));
        double width=radius/(g.step*std::cos(std::abs(d)+radius))+2.;
        if(!(width>0.&&width<2048.)) return 7;
        y0=std::max(0,int(std::floor(y-radius/g.step))+1);
        y1=std::min(g.ny,int(std::ceil(y+radius/g.step)));
        x0=std::max(0,int(std::floor(x-width)));
        x1=std::min(g.nx,int(std::ceil(x+width)));
        stride=x1-x0+1;
        if(y1<=y0||x1<=x0) return 8;
        std::size_t size=std::size_t(y1-y0)*stride;
        if(prefix.size()<size) prefix.resize(size);
        std::fill_n(prefix.begin(),size,Cell{});
        for(int row=y0;row<y1;row++){
            Cell *line=prefix.data()+(row-y0)*stride;
            const double sd=std::sin(.5*(row-y)*g.step),u=sd*sd,fac=1./(cc*g.cd[row]);
            for(int k=0;k<NE;k++){
                if(edge[k]<=u) continue;
                const double z=(edge[k]-u)*fac;
                if(!(z>=0. && z<1.)) return 9;
                double dx=2.*std::asin(std::sqrt(z))/g.step;
                int l=int(std::floor(x-dx))+1-x0,r=int(std::ceil(x+dx))-x0;
                if(l<0||r>=stride) return 10;
                if(l>=r) continue;
                for(int j=0;j<NW;j++){
                    double v=coef[(j/2)*2*NE+2*k+j%2]*g.cd[row];
                    line[l][j]+=v;
                    line[r][j]-=v;
                }
            }
            Cell run{},sum{};
            for(int i=0;i<stride-1;i++){
                int flag=mask[row*g.nx+x0+i];
                for(int j=0;j<NW;j++){
                    run[j]+=line[i][j];
                    line[i][j]=sum[j];
                    if(flag>0&&(j<2||flag==1)) sum[j]+=run[j];
                }
            }
            line[stride-1]=sum;
        }
        return 0;
    }

    // Integrate both projected directions of the anchor aperture over a source disk.
    void accumulate(const Geometry &g,int i,const double *q,const double *src,double *out) const {
        double last[NW/2]={};
        for(int k=0;k<NR;k++){
            const Strip &s=g.rings[i*NR+k];
            const int lo=std::max(y0,s.y0),hi=std::min(y1,s.y1);
            Cell sum{};
            for(int y=lo;y<hi;y++){
                const auto span=g.spans[s.offset+y-s.y0];
                int l=std::max(x0,int(span.x0)),r=std::min(x1,int(span.x1));
                if(l>=r) continue;
                const Cell *line=prefix.data()+(y-y0)*stride;
                const Cell &a=line[l-x0],&b=line[r-x0];
                for(int j=0;j<NW;j++) sum[j]+=b[j]-a[j];
            }
            for(int t=0;t<NW/2;t++){
                double z=q[0]*sum[2*t]+q[1]*sum[2*t+1];
                double *v=out+(t*NZ+int(src[2]))*2*NR+k;
                v[0]+=z-last[t];
                v[NR]+=(z-last[t])*src[4];
                last[t]=z;
            }
        }
    }
};

template<int NW>
int pairs(const Geometry &g,int n,int m,int nc,const double *a0,const double *src,
        const double *edge,const double *profile,const double *elig,const double *basis,
        const uint8_t *flag,double *identity,double *raw,double *audit){
    constexpr int P=NZ*2*NR;
    if(n<1||n>120000||nc<1||nc>8) return 11;
    Profile<NW> patch;
    std::vector<double> chi(m);
    for(int i=0;i<m;i++) chi[i]=src[i*NS+5];
    for(int i=0;i<n;i++){
        const double *a=a0+i*NA,*b=edge+i*NE,*sel=elig+i*nc;
        double *metrics=audit+i*6;
        if(!(a[5]>100.&&a[6]>0.&&a[7]>=0.&&a[7]<=2.&&a[7]==std::floor(a[7])&&
             a[8]>=-1.&&a[8]<m&&a[8]==std::floor(a[8]))) return 12;
        const int self=int(a[8]);
        if((a[7]==0.)!=(self>=0)) return 13;
        bool active=false;
        for(int v=0;v<nc;v++){
            if(!(sel[v]==1.||sel[v]==0.||(NW==4&&sel[v]==-1.))) return 14;
            if(sel[v]!=0.) active=true;
        }
        if(!active) continue;
        int code=patch.fill(g,a,b,profile+4*NE*i,flag);
        if(code) return code;
        double own[P*NW/2]={},other[P*NW/2]={};
        if(self>=0){
            const double *s=src+self*NS;
            if(std::abs(s[0]-a[0])>1.e-7||std::abs(s[1]-a[1])>1.e-7||
                std::abs(s[5]-a[5])>1.e-7) return 15;
            patch.accumulate(g,self,a+9,s,own);
            for(int v=0;v<nc;v++) if(sel[v]!=0.){
                double *u=identity+4*(self*nc+v);
                u[0]+=a[9];u[1]+=a[10];
            }
        }
        double chi2=a[5]*a[5],hole=4.*chi2*b[0];
        if(!(hole>0.&&hole<64.)) return 16;
        const double scale=(a[7]==0.?1.:-.5)*a[6];
        double inv[3],norm[3];
        for(int k=0;k<3;k++){
            inv[k]=1./((8.+4*k)*(8.+4*k)-hole);
            norm[k]=12.*std::sqrt(inv[k]);
        }
        int lo=std::lower_bound(chi.begin(),chi.end(),a[5]-108.-1.e-8)-chi.begin();
        int hi=std::lower_bound(chi.begin(),chi.end(),a[5]+108.+1.e-8)-chi.begin();
        for(int j=lo;j<hi;j++){
            double d=std::abs(chi[j]-a[5]);
            int sign=d<24.?1:((d>=84.&&d<108.)?-1:0);
            if(!sign) continue;
            const double *s=src+j*NS;
            double x=s[6]-a[2],y=s[7]-a[3],z=s[8]-a[4];
            double r=chi2*(x*x+y*y+z*z);
            if(r<hole||r>=256.) continue;
            if(j==self) return 17;
            double dir[2]={};
            metrics[sign==1?0:1]+=1.;
            for(int k=0;k<3;k++){
                if(r>=(8.+4*k)*(8.+4*k)) continue;
                double u=(r-hole)*inv[k];
                double q=sign*std::sqrt(5.)*(1.-6.*u*(1.-u))*norm[k]*s[4];
                metrics[2+k]+=q;
                dir[0]+=q*basis[2*k];
                dir[1]+=q*basis[2*k+1];
            }
            dir[0]*=scale;
            dir[1]*=scale;
            for(int v=0;v<nc;v++) if(sel[v]!=0.){
                double *u=identity+4*(j*nc+v);
                u[2]+=dir[0];u[3]+=dir[1];
            }
            patch.accumulate(g,j,dir,s,other);
        }
        for(int v=0;v<nc;v++) if(sel[v]!=0.){
            int off=sel[v]<0.?P:0;
            for(int j=0;j<P;j++){
                raw[(v*2)*P+j]+=own[off+j];
                raw[(v*2+1)*P+j]+=other[off+j];
            }
        }
        metrics[5]=1.;
    }
    return 0;
}
}

extern "C" int thin_sources(int m,int ny,int nx,int nf,double delta,double dec0,
     const double *src,const double *edge,const double *maps,double *out){
    try{
        Geometry g;
        int rc=g.build(m,ny,nx,delta,dec0,src,edge);
        return rc?rc:aperture(g,m,nf,maps,out);
    }catch(...){return 99;}
}

extern "C" int thin_pairs(int n,int m,int ny,int nx,int nc,int modes,double delta,double dec0,
     const double *src,const double *radii,const double *a,const double *edge,const double *profile,
     const double *elig,const double *basis,const uint8_t *flag,double *id,double *raw,double *audit){
    try{
        Geometry g;
        int rc=g.build(m,ny,nx,delta,dec0,src,radii);
        if(rc) return rc;
        if(modes==1) return pairs<2>(g,n,m,nc,a,src,edge,profile,elig,basis,flag,id,raw,audit);
        if(modes==2) return pairs<4>(g,n,m,nc,a,src,edge,profile,elig,basis,flag,id,raw,audit);
        return 18;
    }catch(...){return 99;}
}
