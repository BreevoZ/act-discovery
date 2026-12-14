// Z124. Nonuniform angular pair moments and Legendre sums. Four fixed fields.
#include <algorithm>
#include <cmath>
#include <cstdint>

static constexpr int P = 4;
static constexpr int B = 256;

extern "C" int pair_moments(int n, const double* xyz, const double* weights,
        int cells, int order, int groups, int threads, double* out) {
    if(n<2 || cells<1 || order<2 || order>48 || groups<1 || threads<1) return 1;
    const double scale=cells/std::acos(-1.);
    // Fixed groups and a fixed reduction order, including if thread count changes.
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int h=0; h<groups; ++h) {
        double* part=out+int64_t(h)*cells*order*P;
        for(int i=h; i<n; i+=groups) {
            const double* u=xyz+3*i;
            for(int j=0; j<i; ++j) {
                const double* v=xyz+3*j;
                double a=0., b=0.;
                for(int k=0; k<3; ++k){
                    a+=(u[k]-v[k])*(u[k]-v[k]);
                    b+=(u[k]+v[k])*(u[k]+v[k]);
                }
                double t=scale*2.*std::atan2(std::sqrt(a),std::sqrt(b));
                int cell=std::min(cells-1,int(t));
                double x=std::clamp(2.*(t-cell)-1.,-1.,1.);
                double w[P];
                for(int p=0; p<P; ++p) w[p]=2.*weights[P*i+p]*weights[P*j+p];
                double* y=part+int64_t(cell)*order*P;
                double next=1., prev=x;
                for(int k=0; k<order; ++k) {
                    for(int p=0; p<P; ++p) y[P*k+p]+=w[p]*next;
                    double r=(2.*x)*next-prev;
                    prev=next;
                    next=r;
                }
            }
        }
    }
    return 0;
}


extern "C" int legendre_sums(int n, const double* x, const double* w,
        int count, int groups, int threads, double* out) {
    if(n<1 || count<1 || groups<1 || threads<1) return 1;
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(int h=0; h<groups; ++h) {
        double* part=out+int64_t(h)*count*P;
        alignas(64) double prev[B],cur[B],pos[B],coef[P][B];
        for(int start=h*B; start<n; start+=groups*B) {
            int size=std::min(B,n-start);
            for(int j=0; j<size; ++j) {
                pos[j]=x[start+j];
                prev[j]=0.;
                cur[j]=1.;
                for(int p=0;p<P;++p) coef[p][j]=w[(start+j)*P+p];
            }
            for(int l=0; l<count; ++l) {
                double s0=0.,s1=0.,s2=0.,s3=0.;
                const double r=1./(l+1.);
                #pragma omp simd reduction(+:s0,s1,s2,s3)
                for(int j=0; j<size; ++j) {
                    double v=cur[j];
                    s0+=coef[0][j]*v;
                    s1+=coef[1][j]*v;
                    s2+=coef[2][j]*v;
                    s3+=coef[3][j]*v;
                    cur[j]=((2.*l+1.)*pos[j]*v-l*prev[j])*r;
                    prev[j]=v;
                }
                part[P*l]+=s0;
                part[P*l+1]+=s1;
                part[P*l+2]+=s2;
                part[P*l+3]+=s3;
            }
        }
    }
    return 0;
}
