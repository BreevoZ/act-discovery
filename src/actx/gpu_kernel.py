"""Optional local CUDA compilation and bounded synchronous array calls using driver APIs."""
from contextlib import contextmanager
import ctypes as ct
import os
from pathlib import Path
import sys
import numpy as np
from .fetch import ROOT


def compile_kernel(path,options):
    source=os.environ.get('ACTX_NVRTC_LIBRARY','libnvrtc.so.13')
    lib=ct.CDLL(source)
    def check(tag,*args):
        ret=getattr(lib,tag)(*args)
        if ret:
            raise RuntimeError(f'{tag} failed with code {ret}')
    major,minor=ct.c_int(),ct.c_int()
    check('nvrtcVersion',ct.byref(major),ct.byref(minor))
    print('NVRTC',major.value,minor.value,flush=True)
    if Path(source).is_absolute():
        # Packaged runtimes can lack a loader path for the adjacent builtins.
        adjacent=Path(source).with_name(f'libnvrtc-builtins.so.{major.value}.{minor.value}')
        if adjacent.is_file():
            builtins_handle=ct.CDLL(str(adjacent))
    p=ct.c_void_p()
    code=path.read_bytes()
    check('nvrtcCreateProgram',ct.byref(p),ct.c_char_p(code),ct.c_char_p(path.name.encode()),0,None,None)
    try:
        flags=(ct.c_char_p*len(options))(*(x.encode() for x in options))
        status=lib.nvrtcCompileProgram(p,len(options),flags)
        n=ct.c_size_t()
        if status:
            check('nvrtcGetProgramLogSize',p,ct.byref(n))
            buf=ct.create_string_buffer(n.value)
            check('nvrtcGetProgramLog',p,buf)
            raise RuntimeError(f'NVRTC status {status} '+buf.value.decode())
        check('nvrtcGetPTXSize',p,ct.byref(n))
        ptx=ct.create_string_buffer(n.value)
        check('nvrtcGetPTX',p,ptx)
        return ptx
    finally:
        check('nvrtcDestroyProgram',ct.byref(p))


@contextmanager
def cuda():
    os.environ['CUDA_CACHE_PATH']=str(ROOT/'.local'/'cuda-cache')
    Path(os.environ['CUDA_CACHE_PATH']).mkdir(parents=True,exist_ok=True)
    drv=ct.CDLL('libcuda.so.1')
    def call(name,*args):
        status=getattr(drv,name)(*args)
        if status:
            message=ct.c_char_p()
            drv.cuGetErrorString(status,ct.byref(message))
            raise RuntimeError(f'{name} failed ({status}), {message.value}')
    call('cuInit',0)
    dev=ct.c_int()
    ctx=ct.c_void_p()
    name=ct.create_string_buffer(128)
    call('cuDeviceGet',ct.byref(dev),0)
    call('cuDeviceGetName',name,len(name),dev)
    call('cuDevicePrimaryCtxRetain',ct.byref(ctx),dev)
    try:
        call('cuCtxSetCurrent',ctx)
        free,total=ct.c_size_t(),ct.c_size_t()
        call('cuMemGetInfo_v2',ct.byref(free),ct.byref(total))
        print('Conda',sys.prefix,'on',name.value.decode(),'free MiB',free.value//2**20,flush=True)
        yield call,free.value
    finally:
        call('cuDevicePrimaryCtxRelease_v2',dev)


@contextmanager
def kernel(name,sizes):
    """Load a project kernel. Buffer sizes are explicit. No import or cache outside this project."""
    if name not in ('assignment_mc','peak_score'):
        raise ValueError('Unknown kernel')
    if min(sizes)<1 or sum(sizes)>768*2**20:
        raise ValueError('Invalid allocation')
    path=Path(__file__).with_name(name+'.cu')
    with cuda() as (call,free):
        if sum(sizes)>free//3:
            raise MemoryError('Insufficient spare CUDA memory')
        ptx=compile_kernel(path,['--std=c++17','--gpu-architecture=compute_89','--fmad=false'])
        mod=ct.c_void_p()
        fn=ct.c_void_p()
        pointers=[]
        call('cuModuleLoadData',ct.byref(mod),ptx)
        try:
            call('cuModuleGetFunction',ct.byref(fn),mod,ct.c_char_p(name.encode()))
            for size in sizes:
                pointer=ct.c_uint64()
                call('cuMemAlloc_v2',ct.byref(pointer),ct.c_size_t(size))
                pointers.append(pointer)
            def run(grid,block,values,inputs,output,skip=0):
                arrays=inputs+[output]
                if (len(arrays)!=len(pointers) or not 0<=skip<=len(inputs) or
                    any(not isinstance(x,np.ndarray) or not x.flags.c_contiguous or x.nbytes>size
                        for x,size in zip(arrays,sizes))):
                    raise ValueError('Invalid buffers')
                for p,x in zip(pointers[skip:],inputs[skip:]):
                    call('cuMemcpyHtoD_v2',p,ct.c_void_p(x.ctypes.data),ct.c_size_t(x.nbytes))
                args=[ct.c_int(x) for x in values]+pointers
                params=(ct.c_void_p*len(args))(*(ct.addressof(a) for a in args))
                call('cuLaunchKernel',fn,*grid,*block,0,None,params,None)
                call('cuCtxSynchronize')
                call('cuMemcpyDtoH_v2',ct.c_void_p(output.ctypes.data),pointers[-1],ct.c_size_t(output.nbytes))
            yield run
        finally:
            for p in pointers:
                call('cuMemFree_v2',p)
            call('cuModuleUnload',mod)

