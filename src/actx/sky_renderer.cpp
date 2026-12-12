#include "radial.hpp"

// design[feature,pixel] initially zero. Each row is the sum over all
// neighboring sources belonging to the same bin and radial component.
extern "C" int paint(int x0,int y0,int width,int height,int nx,double dra,double ddec,
                     int nsrc,const double *objects,const double *weight,int nfeatures,double *design) {
    if (width<1 || height<1 || width>=nx || dra>=0 || ddec<=0 || nsrc<0) return 1;
    const Patch p{x0,y0,width,height,nx,dra,ddec};
    const long pixels=width*height;
    std::vector<double> buf(width);
    for(int l=0;l<nsrc;++l) {
        const double *s=objects+source_size*l;
        const int col=int(s[3]);
        if (col<0 || col+radial_size>nfeatures) return 2;
        p.render(s,buf,[&](int i,int k,double v) {
            design[(col+k)*pixels+i]+=weight[i]*v;
        });
    }
    return 0;
}
