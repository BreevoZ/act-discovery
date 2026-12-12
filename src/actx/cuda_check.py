"""Launch one small arithmetic kernel with the CUDA driver, without installing a GPU stack."""
import ctypes as ct
import os
from pathlib import Path
import sys
from .fetch import ROOT

PTX=b"""
.version 7.0
.target sm_80
.address_size 64

.visible .entry compute(.param .u64 output) {
    .reg .u32 %index, %value;
    .reg .u64 %ptr, %offset, %address;
    ld.param.u64 %ptr, [output];
    mov.u32 %index, %tid.x;
    mad.lo.u32 %value, %index, %index, 7;
    mul.wide.u32 %offset, %index, 4;
    add.u64 %address, %ptr, %offset;
    st.global.u32 [%address], %value;
    ret;
}
"""


def probe():
    os.environ['CUDA_CACHE_PATH']=str(ROOT/'.local'/'cuda-cache')
    Path(os.environ['CUDA_CACHE_PATH']).mkdir(parents=True,exist_ok=True)
    print('Conda prefix',sys.prefix,'/dev/dxg exists',Path('/dev/dxg').exists(),flush=True)
    driver=ct.CDLL('libcuda.so.1')
    def call(name,*args):
        code=getattr(driver,name)(*args)
        if code:
            message=ct.c_char_p()
            driver.cuGetErrorString(code,ct.byref(message))
            raise RuntimeError(f'{name} failed ({code}), {message.value}')
    call('cuInit',0)
    dev=ct.c_int()
    ctx,mod,func=ct.c_void_p(),ct.c_void_p(),ct.c_void_p()
    buf=ct.c_uint64()
    name=ct.create_string_buffer(128)
    call('cuDeviceGet',ct.byref(dev),0)
    call('cuDeviceGetName',name,len(name),dev)
    print(name.value.decode(),flush=True)
    call('cuDevicePrimaryCtxRetain',ct.byref(ctx),dev)
    try:
        call('cuCtxSetCurrent',ctx)
        call('cuModuleLoadData',ct.byref(mod),ct.c_char_p(PTX))
        call('cuModuleGetFunction',ct.byref(func),mod,b'compute')
        data=(ct.c_uint32*256)()
        size=ct.c_size_t(ct.sizeof(data))
        call('cuMemAlloc_v2',ct.byref(buf),size)
        params=(ct.c_void_p*1)(ct.addressof(buf))
        call('cuLaunchKernel',func,1,1,1,256,1,1,0,ct.c_void_p(),params,ct.c_void_p())
        call('cuCtxSynchronize')
        call('cuMemcpyDtoH_v2',data,buf,size)
        if list(data)!=[i*i+7 for i in range(256)]:
            raise ArithmeticError('CUDA result did not match reference')
        print('Verified 256/256 results for i*i+7. First four',data[:4],'last',data[-1],'sum',sum(data))
    finally:
        if buf.value:
            call('cuMemFree_v2',buf)
        if mod.value:
            call('cuModuleUnload',mod)
        call('cuDevicePrimaryCtxRelease_v2',dev)


if __name__=='__main__':
    probe()
