// Each warp shares an angular row. Each lane gets a different assignment of the same labels.
extern "C" __global__ void assignment_mc(int n,int reps,
    const unsigned char *edge,const double *amp,const double *u,
    const double *b,const double *cut,const double *c,const double *z,double *out){
    const int r=blockDim.x*blockIdx.y+threadIdx.x;
    const int i=blockDim.y*blockIdx.x+threadIdx.y;
    if(i>=n || r>=reps) return;
    const double w0=u[3*i],w1=u[3*i+1],kind=u[3*i+2];
    const int a=2*(i*reps+r);
    const double t=z[a],g=z[a+1];
    double raw=0.,clean=0.;
    for(int j=i+1;j<n;j++){
        int code=edge[i*n+j];
        if(!code) continue;
        int k=2*(code-1);
        int p=2*(j*reps+r);
        double d=fabs(t-z[p]);
        if(d<cut[0]) continue;
        int index=(d>=cut[1])+(d>=cut[2])+(d>=cut[3]);
        double weight=(c[index]-g)-z[p+1];
        double val0=(amp[k]-w0)-u[3*j];
        double val1=((amp[k+1]-w1)-u[3*j+1])+(kind!=u[3*j+2] ? b[0] : 0.);
        raw+=val0*weight;
        clean+=val1*weight;
    }
    out[a]=raw;
    out[a+1]=clean;
}
