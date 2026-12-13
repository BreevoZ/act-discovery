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
        fake=SimpleNamespace(WARN=80*g.GiB,STOP=50*g.GiB,Monitor=object,probe=lambda:probe and probe*g.GiB,
                             describe=str,log=lambda *_:None)
        monkeypatch.setattr(g,'current',lambda:g.Sample(d*g.GiB,c*g.GiB,g.time.monotonic_ns(),1,0))
        def run(cmd):
            assert ok and cmd==['--','test']
            assert fake.probe()==min(probe,d)*g.GiB
            monkeypatch.setattr(g,'current',lambda:(_ for _ in ()).throw(TimeoutError()))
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


def test_watch_frames():
    import pytest
    g=script('guarded')
    now=1723456789123
    for line in [b'',b'1 2 3\n',b'1 2 3 4 0\n',b'-1 2 3 2 0\n',
                 b'1 2 1723456789123 3 0', b'1 2 1723456789124 3 0\n',
                 b'1 2 1723456789123 3 2\n',b'9223372036854775808 2 1723456789123 3 0\n',
                 b'1 2 1717456789123 3 0\n']:
        with pytest.raises(ValueError):
            g.decode(line,now)
    assert g.decode(b'1 2 1717456789124 3 0\n',now)==(1,2,1717456789124,3,0)


def test_dual_reader(monkeypatch):
    import pytest
    g=script('guarded')
    now=g.time.monotonic_ns()
    a=g.Sample(92,83,now,1,0)
    b=g.Sample(94,80,now,2,0)
    seen={g.BUS:a,g.BUS+'-spare':b}
    def fake(addr):
        if addr not in seen:
            raise OSError
        return seen[addr]
    monkeypatch.setattr(g,'receive',fake)
    assert g.current()==a._replace(c=80)
    seen[g.BUS+'-spare']=b._replace(unsafe=1)
    with pytest.raises(ValueError):
        g.read_host()
    del seen[g.BUS]
    assert g.current().generation==2 and g.current().unsafe
    seen.clear()
    with pytest.raises(ValueError):
        g.read_host()


def monitor_fixture(monkeypatch):
    g=script('guarded')
    clock=[10**12]
    monkeypatch.setattr(g.time,'monotonic_ns',lambda:clock[0])
    emitted=[]
    monkeypatch.setattr(g,'event',emitted.append)
    # Model only the pause/request transitions. The live check separately exercises the pinned class.
    class Base:
        def __init__(self):
            self.paused=self.resume=False
            self.cancel=None

        def check(self,group,free):
            assert group==920
            if free is None:
                self.paused=True
            elif self.resume and not self.cancel and free>=80*g.GiB:
                self.paused=False
            self.cancel=None
            self.resume=False

    api=SimpleNamespace(Monitor=Base,probe=lambda:direct[0],WARN=80*g.GiB,STOP=50*g.GiB)
    direct=[90*g.GiB]
    stream=[g.Sample(90*g.GiB,80*g.GiB,clock[0],3,0)]
    def sample():
        if not stream[0]:
            raise TimeoutError
        return stream[0]
    monkeypatch.setattr(g,'current',sample)
    checks=g.Checks(api,64)
    assert checks.probe()==90*g.GiB
    state=checks.monitor()()
    def tick(gen=3,sec=2,d=90,c=80,probe=90,stamp=None,unsafe=0):
        clock[0]+=sec*10**9
        direct[0]=None if probe is None else int(probe*g.GiB)
        stream[0]=None if gen is None else g.Sample(int(d*g.GiB),int(c*g.GiB),
                stamp or clock[0],gen,unsafe)
        state.check(920,checks.probe())
        return state.paused
    return tick,state,emitted,clock


def test_suspension(monkeypatch):
    tick,s,events,clock=monitor_fixture(monkeypatch)
    assert not tick()
    assert tick(None)
    before=clock[0]
    assert tick(stamp=before)
    assert tick()
    assert tick(stamp=clock[0])  # same sample repeated
    assert tick(probe=None)
    assert tick()
    assert tick(gen=25)          # new generation starts over
    assert tick(gen=25)
    assert not tick(gen=25)
    assert len(events)==5 and 'resumed manual=False' in events[-1]
    assert tick(gen=26)
    assert tick(gen=26,probe=80)
    assert tick(gen=26)
    assert not tick(gen=26)


def test_latched(monkeypatch):
    for settings in [dict(d=49),dict(unsafe=1),dict(c=7.9),dict(probe=48),dict(sec=45)]:
        tick,s,_,_=monitor_fixture(monkeypatch)
        assert tick(None)
        assert tick(**settings)
        assert tick() and tick() and tick() and s.manual
        s.resume=True
        assert tick(d=80)  # below admission with reservation
        assert tick() and tick()
        s.resume=True
        assert not tick()


def test_cancellation(monkeypatch):
    tick,s,_,_=monitor_fixture(monkeypatch)
    assert tick(probe=None)
    s.cancel=2
    assert tick() and tick() and tick() and s.manual
