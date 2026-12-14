"""Z125. Independent primary comparison using unrounded integer polynomials and FITS bytes."""
import csv
from hashlib import sha256
from fractions import Fraction
from math import comb,factorial,isqrt
from mmap import mmap,ACCESS_READ
from pathlib import Path
from struct import iter_unpack

ROOT=Path(__file__).resolve().parents[2]
IMAGE='act-planck_dr6.02_nilc_ComptonY_deproj_cib_cibdBeta_cibdT_1.7_10.7.fits'
ELL,M,R,D=4000,255,1380029,1<<24
U=1<<150


def explicit(m,r,d):
    """Extract Laurent coefficients using T_2m(sin(omega/2)/s)."""
    positive=[0]*(m+1)
    for a in range(m+1):
        # Expand [2-z-1/z]^a in binomials.
        top=(-1)**(m-a)*m*comb(m+a,2*a)*r**(m-a)*d**a
        p,rem=divmod(top,m+a)
        if rem:
            raise ArithmeticError('non-integral coefficient')
        term=1
        for j in range(a,-1,-1):
            positive[j]+=(-1)**j*p*term
            if j:
                term=term*(a+j)//(a-j+1)
    return tuple(positive[:0:-1]+positive)


def check_low_edge():
    # A different rational upper bound on sine, from a Machin enclosure of pi.
    def arc(inv,last):
        return sum(Fraction((-1)**j,inv**(2*j+1)*(2*j+1)) for j in range(last+1))
    upper=16*arc(5,14)-4*arc(239,5)
    x=upper*ELL/43200
    top=sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(13))
    if top**2>Fraction(R,D):
        raise ArithmeticError('response region')


def strip(source,row):
    """Copy only the bytes of this strip from the mapped primary HDU."""
    i,j=int(row['x']),int(row['y'])
    dx=int(row['direction']=='east')
    dy=int(row['direction']=='north')
    n=int(row['samples'])
    if (n!=2*M+1 or dx+dy!=1 or not (0<=i<=43199-2*M*dx and 0<=j<=10319-2*M*dy)):
        raise ValueError('invalid strip')
    start=2880+4*(43200*j+i)
    step=4*(dx+43200*dy)
    block=b''.join(source[p:p+4] for p in range(start,start+step*n,step))
    if sha256(block).hexdigest()!=row['digest']:
        raise ValueError('binary32 digest')
    return block


def integer_pair(block):
    for (x,) in iter_unpack('>f',block):
        num,den=x.as_integer_ratio()
        value=num*U//den
        # For a nonzero normal value with exponent e the ULP is 2^(e-23).
        radius=1<<max(0,abs(value).bit_length()-25)
        yield value,radius


def run():
    check_low_edge()
    q=explicit(M,R,D)
    n=sum(map(abs,q))
    if sum(q)!=(-R)**M:
        raise ArithmeticError('closed form')
    stats={}
    with (ROOT/'data/raw'/IMAGE).open('rb') as sf, mmap(sf.fileno(),0,access=ACCESS_READ) as image:
        cards=[image[i:i+80].decode('ascii') for i in range(0,2880,80)]
        scalar={t[:8].strip():t[10:30].strip() for t in cards if t[8:10]=='= '}
        if (tuple(scalar[key] for key in ['BITPIX','NAXIS','NAXIS1','NAXIS2'])
            !=('-32','2','43200','10320') or not any(t[:8].strip()=='END' for t in cards)
            or 'BSCALE' in scalar or 'BZERO' in scalar):
            raise ValueError('unexpected FITS layout')
        with (ROOT/'results/act_filter_precision_strips.csv').open(newline='') as f:
            for row in csv.DictReader(f):
                if (int(row['ell'])!=ELL or row['layer']!='triple' or int(row['cap'])!=1
                    or int(row['main'])!=1):
                    raise ValueError('wrong model')
                block=strip(image,row)
                value=radius=0
                for w,(x,e) in zip(q,integer_pair(block),strict=True):
                    value+=w*x
                    radius+=abs(w)*e
                gap=abs(value)-radius-U*(isqrt(2*ELL)+1)*R**M
                if int(gap>0)!=int(row['positive']):
                    raise ArithmeticError('sign difference')
                limit=max(gap,0)/(U*n)
                diff=abs(limit-float(row['lower']))
                item=stats.setdefault((row['area'],row['direction']),[0,0,0.,0.])
                item[0]+=1
                item[1]+=int(gap>0)
                item[2]=max(item[2],limit)
                item[3]=max(item[3],diff)
    if len(stats)!=4 or sum(s[0] for s in stats.values())!=2205:
        raise ArithmeticError('primary design')
    from .act_filter_native import write
    rows=[]
    for (area,direction),p in stats.items():
        if p[-1]>1.e-23:
            raise ArithmeticError('magnitude difference')
        rows.append(dict(area=area,direction=direction,strips=p[0],positive=p[1],peak=p[2],
                         discrepancy=p[3]))
    print(rows,flush=True)
    write('precision_audit',rows)


if __name__=='__main__':
    run()
