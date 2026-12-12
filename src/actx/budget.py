"""Summarize the acquisition ledger without revealing local paths or recording remote credentials."""
from collections import Counter
import json
from .fetch import DATA,LEDGER,LIMIT,spent


def audit():
    rows=[json.loads(x) for x in LEDGER.read_text().splitlines()]
    paid=Counter()
    for r in rows:
        paid[r['key']]+=r['bytes']
    known={}
    groups={}
    for name in ['checksums','ancillary_checksums','tile_checksums','xray_images','range_checksums']:
        records=json.loads((DATA/(name+'.json')).read_text())
        assert not (records.keys()&known.keys())
        known.update(records)
        groups[name]=dict(entries=len(records),content_bytes=sum(x['bytes'] for x in records.values()),
                          ledger_bytes=sum(paid[k] for k in records))
    assert paid.keys()==known.keys(), 'Missing or outstanding transfer'
    extra={k:paid[k]-v['bytes'] for k,v in known.items() if paid[k]!=v['bytes']}
    assert all(amount>=0 for amount in extra.values())
    assert spent()<=LIMIT
    return dict(first=rows[0]['utc'],latest=rows[-1]['utc'],ledger_bytes=spent(),limit_download_manager=LIMIT,
                distinct_bytes=sum(r['bytes'] for r in known.values()),groups=groups,
                surplus_reservations=extra)


if __name__=='__main__':
    print(json.dumps(audit(),indent=2,sort_keys=True))
