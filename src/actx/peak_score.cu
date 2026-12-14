// Per-model logistic objective, gradient and packed symmetric Hessian.
// 128 threads per block, fixed reduction order, one block per model and shard.
extern "C" __global__ void peak_score(int n, int shards,
    const double *data, const double *grid, const double *coef, double *out) {
    const int j=blockIdx.x, chunk=blockIdx.y, tid=threadIdx.x;
    const int lane=tid&31, warp=tid/32;
    double acc[55]={0.};
    const double invL=1./log(1367.5/887.5);
    for (int i=tid+chunk*128; i<n; i+=128*shards) {
        const double x=data[i+2*n], z=data[i+3*n], y=data[i+4*n];
        const double flux=x-grid[2*j]*(x-data[i]);
        const double mid=z-grid[2*j+1]*(z-data[i+n]);
        const double c=fmin(.9,fmax(-1.8,(mid-flux)*invL))+.7;
        const double f=flux-log(50.), h=fmax(0.,c-.2);
        const double v[9]={1.,f,c,f*f,c*c,f*c,h,f*h,c*h};
        double eta=0.;
        #pragma unroll
        for (int m=0; m<9; m++) eta+=coef[9*j+m]*v[m];
        const double ex=exp(-fabs(eta));
        const double p=(eta>0. ? 1. : ex)/(1.+ex), w=p*(1.-p);
        acc[0]+=log1p(ex)+(y==0. ? fmax(0.,eta) : fmax(0.,-eta));
        #pragma unroll
        for (int m=0; m<9; m++) {
            acc[1+m]+=(p-y)*v[m];
            #pragma unroll
            for (int r=0; r<=m; r++) acc[10+m*(m+1)/2+r]+=(v[m]*w)*v[r];
        }
    }
    __shared__ double partial[4][55];
    #pragma unroll
    for (int m=0; m<55; m++) {
        double x=acc[m];
        #pragma unroll
        for (int k=16; k>0; k/=2) x+=__shfl_down_sync(0xffffffffu,x,k);
        if (!lane) partial[warp][m]=x;
    }
    __syncthreads();
    if (tid<55) {
        double x=partial[0][tid]+partial[1][tid]+partial[2][tid]+partial[3][tid];
        out[(j*shards+chunk)*55+tid]=x;
    }
}
