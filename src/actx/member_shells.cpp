// Z33. Sums of circular annular templates at native map pixel centers.
// A source can contribute from outside a patch. The caller unwraps longitude.
#include <cmath>
#include <algorithm>
#include <cstddef>

extern "C" int member_shells(int n,int ny,int nx,int begin,int height,int groups,
        int marks,int bins,double step,double dec0,const double *rows,
        const double *sin2,double *buf){
    if(n<0||n>500000||ny<=0||ny>2048||nx<=0||nx>2048||begin<0||begin>=ny||
       height<=0||height>ny-begin||groups<1||groups>64||marks<1||marks>4||
       bins<1||bins>32||groups*marks*bins>512||
       !(step>0. && step<.01 && std::abs(dec0)<1.3 && std::abs(dec0+ny*step)<1.3))
        return 1;
    int nc=groups*marks*bins;
    const std::size_t stride=std::size_t(nx+1)*nc;
    std::fill(buf,buf+stride*height,0.);
    for(int i=0;i<n;i++){
        const double *p=rows+i*(3+marks);
        double x=p[0], y=p[1], d=dec0+y*step;
        if(!(std::abs(x)<1.e6 && std::abs(y)<1.e6 && std::abs(d)<1.4 &&
            p[2]>=0. && p[2]<groups && p[2]==std::floor(p[2]))) return 2;
        int group=int(p[2]);
        const double *v=sin2+i*bins;
        if(!(v[bins-1]>0. && v[bins-1]<.005)) return 3;
        double radius=2.*std::asin(std::sqrt(v[bins-1]))/step;
        int lo=std::max(begin,int(std::floor(y-radius))+1);
        int hi=std::min(begin+height,int(std::ceil(y+radius)));
        if(hi<=lo) continue;
        double cd=std::cos(d);
        for(int yy=lo;yy<hi;yy++){
            double sd=std::sin(.5*(yy-y)*step);
            double u=sd*sd, fac=1./(cd*std::cos(dec0+yy*step));
            double *line=buf+(yy-begin)*stride+group*marks*bins;
            for(int j=0;j<bins;j++){
                if(v[j]<=u) continue;
                double sr=(v[j]-u)*fac;
                if(!(sr>=0. && sr<1.)) return 4;
                double dx=2.*std::asin(std::sqrt(sr))/step;
                int left=std::max(0,int(std::floor(x-dx))+1);
                int right=std::min(nx,int(std::ceil(x+dx)));
                if(left>=right) continue;
                for(int t=0;t<marks;t++){
                    int k=t*bins+j;
                    line[left*nc+k]+=p[3+t];
                    line[right*nc+k]-=p[3+t];
                }
            }
        }
    }
    double run[512];
    for(int j=0;j<height;j++){
        std::fill(run,run+nc,0.);
        for(int x=0;x<=nx;x++){
            double *row=buf+j*stride+x*nc;
            for(int k=0;k<nc;k++) run[k]+=row[k];
            for(int k=0;k<nc;k+=bins){
                row[k]=run[k];
                for(int t=1;t<bins;t++) row[k+t]=run[k+t]-run[k+t-1];
            }
        }
    }
    return 0;
}
