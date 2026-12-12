"""Subset the DR1 MAIN source table with bounded memory."""
import gzip
import numpy as np
from scipy.spatial import cKDTree
from .fetch import raw,DERIVED
from .robustness import xyz
from .geometry import ARCMIN,vector

FIELDS=['ra','dec','source_extent','extent_likelihood','b0_detect_likelihood','b1_count_rate','b1_counts',
        'skyfield_number','ra_raw','dec_raw']
PATH=DERIVED/'erass1main.npz'


def extract():
    fields=[]
    with gzip.open(raw('pointsrc'),'rb') as rows:
        for line in rows:
            if line.startswith(b'field['):
                fields.append(line.split(b']')[0].split(b'[')[1].decode('ascii'))
            if line.strip()==b'<DATA>':
                break
        assert len(fields)==250
        idx=[fields.index(x) for x in FIELDS]
        n=0
        data=np.empty((1_100_000,len(idx)),dtype=float)
        limit=max(idx)+1
        for line in rows:
            if line.startswith(b'<END>') or line.startswith(b'</DATA>'):
                break
            entry=line.split(b'|',limit)
            if not entry[0].strip():
                continue
            data[n]=[float(entry[i] or 'nan') for i in idx]
            n+=1
    data=data[:n]
    assert np.isfinite(data[:,:3]).all()
    np.savez(PATH,**dict(zip(FIELDS,data.T)))
    print('Sources',n,'point-like',np.count_nonzero(data[:,2]==0),'bad fields',np.isnan(data).sum(axis=0))


class Points:
    def __init__(self):
        t=np.load(PATH)
        valid=t['source_extent']==0
        self.ra=t['ra'][valid]
        self.dec=t['dec'][valid]
        self.cts=t['b1_counts'][valid]
        self.rate=t['b1_count_rate'][valid]
        self.t=cKDTree(xyz(self.ra,self.dec))

    def around(self,ra,dec,radius):
        ids=self.t.query_ball_point(xyz(ra,dec)[0],2*np.sin(ARCMIN*radius/2))
        v=vector(ra,dec,self.ra[ids],self.dec[ids])
        return v,self.cts[ids],self.rate[ids]


if __name__=='__main__':
    extract()
