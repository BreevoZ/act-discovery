// Beam-smoothed Gaussian basis on the native sphere. Clip the rectangular
// working area before evaluating exact source-to-pixel angular separations.
#pragma once
#include <cmath>
#include <algorithm>
#include <vector>

constexpr int radial_size=3;
constexpr int source_size=11;
constexpr double max_log=5.5*5.5*.5;

struct Patch {
    int x0,y0,width,height,nx;
    double dra,ddec;

    // Source record: floating x and y in the full map, dec (rad), first
    // feature, three amplitudes, three inverse twice-variances, max radius.
    template<class F>
    inline void render(const double *s,std::vector<double>& buf,F add) const {
        const double x=s[0]+nx*std::nearbyint((x0+width*.5-s[0])/nx);
        const double y=s[1],d=s[2],cd=std::cos(d),r=s[10];
        const double dx=std::asin(std::min(1.,std::sin(r)/cd))/std::abs(dra);
        int i0=std::max(x0,int(std::ceil(x-dx))),i1=std::min(x0+width-1,int(std::floor(x+dx)));
        int j0=std::max(y0,int(std::ceil(y-r/ddec))),j1=std::min(y0+height-1,int(std::floor(y+r/ddec)));
        if (i1<i0 || j1<j0) return;
        for (int i=i0;i<=i1;++i) {
            const double h=std::sin(.5*dra*(i-x));
            buf[i-i0]=h*h;
        }
        const double limit=std::sin(.5*r)*std::sin(.5*r);
        for (int j=j0;j<=j1;++j) {
            const double dy=ddec*(j-y),t=std::sin(.5*dy),u=t*t,v=cd*std::cos(d+dy);
            for (int i=i0;i<=i1;++i) {
                const double hav=u+v*buf[i-i0];
                if (hav>limit) continue;
                const double gamma=2*std::asin(std::sqrt(hav)),rr=gamma*gamma;
                const int pos=(j-y0)*width+(i-x0);
                for (int k=radial_size-1;k>=0;--k) {
                    const double exponent=rr*s[k+7];
                    if(exponent>max_log) break;
                    add(pos,k,s[k+4]*std::exp(-exponent));
                }
            }
        }
    }
};
