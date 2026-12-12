"""Optional double-precision cuBLAS Gram matrices, using the installed C ABI only.

No Python packages from outside act-research. Only used on approved CUDA runs.
The CPU implementation in sky_gram works with the ordinary environment.yml.
"""
from contextlib import contextmanager
import ctypes as ct
import os
from pathlib import Path
import sys
import numpy as np
from .fetch import ROOT


@contextmanager
def gpu_gram(max_rows,max_pixels):
    """Yield a synchronous function taking C-ordered (features, pixels) doubles."""
    os.environ['CUDA_CACHE_PATH']=str(ROOT/'.local'/'cuda-cache')
    Path(os.environ['CUDA_CACHE_PATH']).mkdir(parents=True,exist_ok=True)
    drv=ct.CDLL('libcuda.so.1')
    lib=ct.CDLL(os.environ.get('ACTX_CUBLAS_LIBRARY','libcublas.so.13'))
    def call(name,*args):
        cuda=name.startswith('cu') and not name.startswith('cublas')
        code=getattr(drv if cuda else lib,name)(*args)
        if code:
            message=ct.c_char_p()
            if cuda:
                drv.cuGetErrorString(code,ct.byref(message))
            raise RuntimeError(f'{name} failed ({code}), {message.value}')
    dev=ct.c_int()
    ctx,handle=ct.c_void_p(),ct.c_void_p()
    data,out=ct.c_uint64(),ct.c_uint64()
    name=ct.create_string_buffer(128)
    ver=ct.c_int()
    one,zero=ct.c_double(1),ct.c_double(0)
    call('cuInit',0)
    call('cuDeviceGet',ct.byref(dev),0)
    call('cuDeviceGetName',name,len(name),dev)
    call('cuDevicePrimaryCtxRetain',ct.byref(ctx),dev)
    try:
        call('cuCtxSetCurrent',ctx)
        call('cublasCreate_v2',ct.byref(handle))
        call('cublasGetVersion_v2',handle,ct.byref(ver))
        print('Conda',sys.prefix,'on',name.value.decode(),'cuBLAS',ver.value,flush=True)
        call('cuMemAlloc_v2',ct.byref(data),ct.c_size_t(8*max_rows*max_pixels))
        call('cuMemAlloc_v2',ct.byref(out),ct.c_size_t(8*max_rows**2))
        def gram(a):
            r,n=a.shape
            if (a.dtype!=np.float64 or not a.flags.c_contiguous or
                    not 1<=r<=max_rows or not 1<=n<=max_pixels):
                raise ValueError('Unexpected GPU input')
            result=np.empty((r,r),dtype=np.float64)
            call('cuMemcpyHtoD_v2',data,ct.c_void_p(a.ctypes.data),ct.c_size_t(a.nbytes))
            # The input looks like a column-major (n,r) matrix to cuBLAS.
            # op(A) = transpose, op(B) = identity. The result is symmetric.
            call('cublasDgemm_v2',handle,1,0,r,r,n,ct.byref(one),data,n,data,n,
                 ct.byref(zero),out,r)
            call('cuMemcpyDtoH_v2',ct.c_void_p(result.ctypes.data),out,ct.c_size_t(result.nbytes))
            return result
        yield gram
    finally:
        if out.value:
            call('cuMemFree_v2',out)
        if data.value:
            call('cuMemFree_v2',data)
        if handle.value:
            call('cublasDestroy_v2',handle)
        call('cuDevicePrimaryCtxRelease_v2',dev)


if __name__=='__main__':
    rng=np.random.default_rng(209738)
    with gpu_gram(124,57600) as gram:
        for shape in [(17,193),(124,57600)]:
            a=rng.normal(size=shape)
            result=gram(a)
            truth=a@a.T
            diff=np.linalg.norm(result-truth)/np.linalg.norm(truth)
            print('Input',a.shape,'relative Frobenius error',diff,flush=True)
            np.testing.assert_allclose(result,truth,rtol=1.e-11,atol=1.e-10)
