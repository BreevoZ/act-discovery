// Z24e. Truncated convolution for P(sum of selected integer magnitudes <= threshold).
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <vector>

extern "C" int sign_cdf(int n,const std::int64_t* w,int m,const double* pi,
                        int threads,double* result) {
    if (n<1 || n>4096 || m<1 || m>128 || threads<1 || threads>4) return 1;
    for (int j=0;j<m;++j)
        if (!(pi[j]>=0.5 && pi[j]<1.0)) return 2;
    int threshold=0;
    std::vector<int> steps;
    for (int i=0;i<n;++i) {
        if (w[i]<-2100000 || w[i]>2100000) return 3;
        if (!w[i]) continue;
        if (w[i]<0) threshold-=int(w[i]);
        if (threshold>2100000) return 4;
        steps.push_back(std::abs(int(w[i])));
    }
    std::sort(steps.begin(),steps.end());
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (int j=0;j<m;++j) {
        double p=pi[j],q=1.-p;
        std::vector<double> left(threshold+1),right(threshold+1);
        left[0]=1.;
        int last=0;
        for (int dx:steps) {
            int next=std::min(threshold,last+dx);
            // Unreached coefficients are zero in both buffers. Support only grows.
            int stop=std::min(dx,next+1);
            for (int k=0;k<stop;++k) right[k]=p*left[k];
            for (int k=dx;k<=next;++k) right[k]=p*left[k]+q*left[k-dx];
            left.swap(right);
            last=next;
        }
        long double total=0.;
        for (int k=0;k<=last;++k) total+=left[k];
        result[j]=double(total);
    }
    return 0;
}
