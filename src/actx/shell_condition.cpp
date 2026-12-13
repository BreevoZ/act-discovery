// Z21b. Angular rows are fixed. Permutations select the target distance and its
// template row. Both angular compensation and radial membership are recomputed.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
struct Entry { int j,bin; };
struct Moves { int j,from; };
struct Side { double m=0.,L=0.,Q=0.; };
inline int circle(double r,const double *e){
    return (r>=e[0])+(r>=e[1])+(r>=e[2])+(r>=e[3]);
}
constexpr int G=32;
constexpr int H=G*4;
constexpr int COL=13;

inline void measure(int n,Side (*x)[2],const double *u,double *out,double *grad){
    double pos=0.,neg=0.,diag=0.,pred=0.,pair=0.,local=0.,local_pair=0.;
    double means[2]={},delta[2]={},v[H],D[H];
    int active[H],number=0;
    for(int i=0;i<n;++i){
        const Side &a=x[i][0],&b=x[i][1];
        if(a.m+b.m==0.) continue;
        active[number++]=i;
        pos+=a.L; neg+=b.L;
        diag+=a.Q-b.Q; D[i]=a.Q+b.Q;
        pred+=u[i]*D[i]; grad[i]+=D[i];
        v[i]=(a.m-b.m)/(a.m+b.m);
        local+=v[i]*D[i];
        if(a.m>=2. && b.m>=2.){
            double w=2.*a.m*b.m/(a.m+b.m);
            for(int l=0;l<2;++l){
                const Side &r=x[i][l];
                const double y=r.L/r.m;
                means[l]+=w*y;
                delta[l]+=w*w*(y*y-(r.L*r.L-r.Q)/(r.m*(r.m-1.)));
            }
        }
    }
    for(int a=0;a<number;++a){
        const int i=active[a];
        double d=0.;
        for(int b=0;b<number;++b){
            const int j=active[b];
            const double z=x[i][0].L*x[j][0].L+x[i][1].L*x[j][1].L-(i==j?D[i]:0.);
            const double base=1.+u[i]*u[j],alt=1.+v[i]*v[j];
            if(base>0.){
                const double w=z/base;
                pair+=w*(u[i]+u[j]);
                d+=2.*w*(1.-u[j]*u[j])/base;
            }
            if(alt>0.) local_pair+=z*(v[i]+v[j])/alt;
        }
        grad[n+i]+=d;
    }
    const double o=pos-neg,e=pos+neg,A=means[0]*means[0],B=means[1]*means[1];
    out[0]=o*o; out[1]=e*e; out[2]=o*e; out[3]=diag;
    out[4]=pred; out[5]=pair; out[6]=local; out[7]=local_pair;
    out[8]=A-delta[0]-B+delta[1]; out[9]=A+B;
    out[10]=o; out[11]=e; out[12]=o*e-pred-pair;
}
}

extern "C" int shell_condition(int n,int m,int ng,int rep,int broad,int workers,
        const double *target,const double *source,const int64_t *start,const int64_t *perms,
        const double *edge,const double *weight,const double *mu,double *out,double *gradient){
    if(n<=0 || n>50000 || m<ng || m>150000 || ng<=0 || ng>G || rep<=broad+1 ||
       broad<1 || workers<1 || workers>6 || start[0] || start[ng]!=m) return 1;
    for(int h=0;h<ng;++h)
        if(start[h]<0 || start[h]>=start[h+1] || start[h+1]>m) return 2;
    for(int64_t i=0;i<int64_t(n)*rep;++i)
        if(perms[i]<0 || perms[i]>=n) return 3;
    for(int k=0;k<5;++k)
        if(!(edge[k]>0.) || (k && !(edge[k]>edge[k-1]))) return 4;
    double radii[4];
    for(int k=0;k<4;++k) radii[k]=edge[k+1]*edge[k+1];
    double low=target[3],high=low;
    std::vector<std::vector<Entry>> windows(n);
    for(int i=0;i<n;++i){
        const double chi=target[4*i+3];
        low=std::min(low,chi); high=std::max(high,chi);
        for(int h=0;h<ng;++h){
            for(int j=start[h];j<start[h+1];++j){
                const double s=chi-source[4*j+3],z=std::abs(s);
                if(z>=edge[0] && z<edge[4]){
                    const int k=(z>=edge[1])+(z>=edge[2])+(z>=edge[3]);
                    windows[i].push_back({j,8*h+2*k+(s<0.)});
                }
            }
        }
    }
    low*=low; high*=high;
    const int dim=ng*4;
    // Fixed lanes give reproducible reduction order, including the training gradient.
    #pragma omp parallel for schedule(static) num_threads(workers)
    for(int lane=0;lane<workers;++lane){
        std::vector<double> r(m);
        std::vector<Moves> variable[G];
        for(int i=lane;i<n;i+=workers){
            const double *p=target+4*i;
            int base[G][5]={};
            for(int h=0;h<ng;++h){
                auto &subset=variable[h]; subset.clear();
                for(int j=start[h];j<start[h+1];++j){
                    const double *q=source+4*j;
                    const double a=p[0]-q[0],b=p[1]-q[1],c=p[2]-q[2];
                    r[j]=a*a+b*b+c*c;
                    const int k=circle(low*r[j],radii);
                    ++base[h][k];
                    if(k!=circle(high*r[j],radii)) subset.push_back({j,k});
                }
            }
            for(int z=0;z<rep;++z){
                const int row=perms[int64_t(i)*rep+z];
                const double chi=target[4*row+3],scale=chi*chi;
                int count[H*2][5]={};
                for(const auto &v:windows[row])
                    ++count[v.bin][circle(r[v.j]*scale,radii)];
                Side data[H][2]{};
                for(int h=0;h<ng;++h){
                    int number[5];
                    std::copy(base[h],base[h]+5,number);
                    for(const auto &item:variable[h]){
                        --number[item.from];
                        ++number[circle(scale*r[item.j],radii)];
                    }
                    double fraction[4];
                    int tail=number[4];
                    for(int g=3;g>=1;--g){
                        tail+=number[g];
                        fraction[g]=tail ? double(number[g])/tail : 0.;
                    }
                    for(int k=0;k<4;++k){
                        const int leg=4*h+k;
                        double mean=0.;
                        for(int g=1;g<=4;++g){
                            const double w=g<4 ? weight[4*g+k] : 0.;
                            if(g<4) mean+=fraction[g]*w;
                            const double W=w-mean;
                            for(int s=0;s<2;++s){
                                Side &d=data[leg][s];
                                const int amount=count[2*leg+s][g];
                                d.m+=amount; d.L+=amount*W; d.Q+=amount*W*W;
                            }
                        }
                    }
                }
                const int group=(z>0)+(z>broad);
                double *g=gradient+((int64_t(lane)*3+group)*n+row)*2*dim;
                measure(dim,data,mu+int64_t(row)*dim,out+(int64_t(i)*rep+z)*COL,g);
            }
        }
    }
    return 0;
}
