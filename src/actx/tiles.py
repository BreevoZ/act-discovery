"""Define an independent, out-of-bounds X-ray image sample for checking phases."""
import json
import numpy as np
import requests
from .catalog import table
from .fetch import DATA

BASE = "https://heasarc.gsfc.nasa.gov/FTP/srg/data/erosita/erass1/obs"


def calibration(x):
    return ((x['PCONT'] < 0.1) & (x['CTS500'] >= 200)
            & ((x['DEC'] < -64) | (x['DEC'] > 24))
            & (x['BEST_Z'] > .05) & (x['R500'] > 0)
            & np.char.startswith(x['DETUID'].astype(str), 'em01'))


def tile_url(tile):
    return f"{BASE}/{tile[3:]}/{tile[:3]}/EXP_010/em01_{tile}_024_Image_c010.fits.gz"


def define():
    with table('xray') as x:
        ids = sorted(set(i[5:11] for i in x['DETUID'][calibration(x)]))
    path = DATA/'tiles.json'
    records = json.loads(path.read_text()) if path.exists() else {}
    with requests.Session() as session:
        for tile in ids:
            if tile in records:
                continue
            url = tile_url(tile)
            reply = session.head(url, timeout=20)
            reply.raise_for_status()
            records[tile] = [int(reply.headers['Content-Length']), url]
            path.write_text(json.dumps(records, indent=2, sort_keys=True)+'\n')
    assert sorted(records) == ids
    print(len(ids), "tiles;", sum(r[0] for r in records.values()),"bytes")


if __name__ == '__main__':
    define()
