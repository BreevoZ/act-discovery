import numpy as np
import pandas as pd
from actx.endpoint import simulate
from actx.bridge_mock import grid,contrast
from actx.two_center import evaluate
from actx.geometry import ARCMIN,vector,destination
from actx.sky_gram import coords
from actx.sky_calibration import slopes

HDR=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
         CRPIX1=1.,CRPIX2=7560.5,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=10320)


def test_endpoint_projection():
    p=pd.DataFrame([[180.013,-52.34,14.19,.53]],columns=['ra','dec','sep','phi'])
    prof=np.array([[[4.*ARCMIN,.03,.12**2,.34**2,.90**2,.012,.02,.03],
                    [2.*ARCMIN,.10,.12**2,.34**2,.90**2,.01,.02,.15]]])
    delta=1.e-4
    scenarios=[(0.,0.),(.15,.3),(delta,0.),(-delta,0.),(0.,delta),(0.,-delta)]
    data=simulate(HDR,p,prof,scenarios,workers=1)[0]
    np.testing.assert_allclose(data[0],(data[5]-data[6])/(2*delta),atol=1.e-8)
    np.testing.assert_allclose(data[1],(data[7]-data[8])/(2*delta),atol=1.e-8)
    np.testing.assert_allclose(data[2],(.5*(data[5]+data[6])-data[3])/delta**2,atol=2.e-7)
    ra,dec,sep,phi=p.values[0]
    x,_,s,area,(iy,ix)=grid(ra,dec,sep,phi,2.,HDR)
    a,d=coords(HDR,ix,iy)
    image=np.zeros(len(x))
    for alpha,row in zip([phi+np.pi,phi],prof[0]):
        r0,d0=destination(ra,dec,sep/2,alpha)
        angle=np.angle(vector(r0,d0,ra,dec))
        z=vector(r0,d0,a,d)*ARCMIN*np.exp(-1j*angle)/row[0]
        for j in range(3):
            vx=row[2+j]*np.exp(.6)+row[1]
            vy=row[2+j]*np.exp(-.6)+row[1]
            image+=row[5+j]/np.sqrt(vx*vy)*np.exp(-.5*((z.real-.15)**2/vx+z.imag**2/vy))
    c=sep*ARCMIN/2
    h=2*np.sin(c)
    for j in range(6):
        k=evaluate(s,x*x,h*h,(h/(2*np.tan(c)))**2,j%3+1,axis=j>=3)
        np.testing.assert_allclose(contrast(k,area,image),data[4,j],atol=1.e-11)


def test_calibration_with_empty_stratum():
    x=np.array([[1.,2.,3.,7.,4.,1.,2.,4.]]*2)
    group=np.repeat([True,False],4)
    cell=np.tile([0,0,1,1],2)
    slopes_true=np.where(group,.57,-1.3)
    y=x[0]*slopes_true+3.*cell
    w=np.array([[1.]*8,[1.,1.,0.,0.,0.,0.,1.,.4]])
    a,b=slopes(x,y,cell,group,w)
    np.testing.assert_allclose(a[0],.57)
    np.testing.assert_allclose(b[0],-1.3)
