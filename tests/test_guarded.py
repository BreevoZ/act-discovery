"""Synthetic interlock inputs. No signal delivery, external access or Windows dependency."""
import importlib.util
import os
from pathlib import Path
from types import SimpleNamespace


def script(name):
    p=Path(__file__).resolve().parents[1]/'scripts'/(name+'.py')
    spec=importlib.util.spec_from_file_location(name,p)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_guard(monkeypatch):
    g=script('guarded')
    monkeypatch.setenv('CONDA_PREFIX',str(g.PY))
    for d,c,probe,reserve,ok in [(90,90,None,1,False),(91,7,92,1,False),
                               (79,100,89,1,False),(91,50,79,0,False),
                               (80,100,80,1,False),(81,100,82,1024,True),
                               (90,100,90,10241,False)]:
        fake=SimpleNamespace(WARN=80*g.GiB,probe=lambda:probe and probe*g.GiB,
                             describe=str,log=lambda *_:None)
        monkeypatch.setattr(g,'read_host',lambda:(d*g.GiB,c*g.GiB))
        def run(cmd):
            assert ok and cmd==['--','test']
            assert fake.probe()==min(probe,d)*g.GiB
            monkeypatch.setattr(g,'read_host',lambda:(_ for _ in ()).throw(TimeoutError()))
            assert fake.probe() is None
            return 0
        fake.main=run
        assert g.run(fake,['test'],reserve)==(0 if ok else 75)


def test_storage_links(tmp_path):
    s=script('storage')
    p=tmp_path/'.local/replay01'
    p.mkdir(parents=True)
    f=p/'original'
    f.write_bytes(b'data')
    os.link(f,p/'copy')
    (p/'loop').symlink_to(p)
    snapshot=s.disk_tree(tmp_path)
    assert snapshot['details']['files']==snapshot['details']['symlinks']==1
    assert snapshot['details']['multiply_linked_references']==1
    assert snapshot['bytes']==512*sum(v.lstat().st_blocks for v in (
                 tmp_path,p.parent,p,f,p/'loop'))
    assert snapshot['allocated']['replays']==512*sum(v.lstat().st_blocks for v in (p,f,p/'loop'))
