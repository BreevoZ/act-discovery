"""Guarded foreground batches on this WSL installation. See research/storage.md."""
import argparse
import csv
import datetime
import hashlib
import importlib.util
import os
from pathlib import Path
import selectors
import select
import struct
from typing import NamedTuple
import signal
import socket
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
PY = ROOT / ".local/envs/act-research"
INTERLOCK = Path(os.environ.get("ACT_GUARD", "/mnt/c/Users/31000/wsl-recovery/guard/act_guard.py"))
SHA = "6b0a0db1b9a069c54173d08d8a13167abe70262954222afb1c339aef03d5a158"
GiB = 1 << 30
BASE = ROOT / ".local/disk"
BUS = "\0act-disk-v2-" + str(os.getuid()) + "-" + hashlib.sha256(str(ROOT).encode()).hexdigest()[:16]
VHDX = Path("/mnt/d/WSL/Ubuntu/ext4.vhdx")
C_MIN = 8*GiB
FRESH_NS = 6_000_000_000
RETRY_S = 40
# Use a request pipe. EOF makes PowerShell exit even if its WSL parent dies.
PS = r"""
$ErrorActionPreference='Stop'
$d=[IO.DriveInfo]::new('D:\')
$c=[IO.DriveInfo]::new('C:\')
while ([Console]::ReadLine() -eq 'sample') {
  if (-not $d.IsReady -or $d.DriveType -ne [IO.DriveType]::Fixed -or
      -not $c.IsReady -or $c.DriveType -ne [IO.DriveType]::Fixed) { exit 2 }
  [Console]::Out.WriteLine(('{0} {1}' -f $d.AvailableFreeSpace,$c.AvailableFreeSpace))
  [Console]::Out.Flush()
}
"""


def guard():
    if not (Path(sys.prefix) == PY and (PY/'conda-meta').is_dir() and Path.cwd() == ROOT):
        raise RuntimeError('Use the project act-research interpreter from the repository root')
    if hashlib.sha256(INTERLOCK.read_bytes()).hexdigest() != SHA:
        raise RuntimeError('Review changed interlock first')
    spec = importlib.util.spec_from_file_location("act_guard", INTERLOCK)
    g = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(g)
    if (g.WARN, g.STOP) != (80*GiB, 50*GiB):
        raise RuntimeError('Guard thresholds changed')
    return g


class Sample(NamedTuple):
    d: int
    c: int
    stamp: int      # monotonic time of the request, never time of receipt
    generation: int # unique across reader and supervisor restarts
    unsafe: int     # sticky for this supervisor's lifetime


def valid(sample, now):
    return (0 <= now-sample.stamp < FRESH_NS and 0 < sample.generation <= sample.stamp
            and sample.unsafe in (0,1) and 0 <= sample.d < 2**63 and 0 <= sample.c < 2**63)


def decode(line, now):
    parts=line.split()
    if (not line.endswith(b'\n') or len(parts)!=5
            or not all(v.isdigit() and len(v)<=19 for v in parts)):
        raise ValueError('Malformed telemetry')
    sample=Sample(*map(int,parts))
    if not valid(sample,now):
        raise ValueError('Invalid or stale telemetry')
    return sample


def receive(address):
    with socket.socket(socket.AF_UNIX) as client:
        client.settimeout(.45)
        client.connect(address)
        _,uid,_=struct.unpack('3i',client.getsockopt(socket.SOL_SOCKET,socket.SO_PEERCRED,12))
        if uid!=os.getuid():
            raise ValueError('Foreign telemetry peer')
        s=client.recv(128)
    return decode(s,time.monotonic_ns())


class NoReaders(OSError):
    """Neither abstract socket has a listener."""


def current():
    """Require a live reader. A lower reading or hard veto on either wins."""
    readings=[]
    refused=0
    for address in (BUS,BUS+'-spare'):
        try:
            readings.append(receive(address))
        except ConnectionRefusedError:
            refused+=1
        except (OSError,ValueError):
            pass
    now=time.monotonic_ns()
    live=[s for s in readings if valid(s,now)]
    if refused==2:
        raise NoReaders
    if not live:
        raise ValueError('No fresh Windows telemetry')
    # The identity and request time always refer to the selected live stream.
    return live[0]._replace(d=min(s.d for s in readings),c=min(s.c for s in readings),
                            unsafe=max(s.unsafe for s in readings))


def read_host():
    s=current()
    if s.unsafe:
        raise ValueError('Host interlock latched')
    return s.d,s.c


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')


def event(msg):
    """Allow neither missing terminal output nor an event log error to disable a stop."""
    data=f'{utc()} pid={os.getpid()} {msg}\n'.encode()
    try:
        fd=os.open(BASE/'events.log',os.O_APPEND|os.O_CREAT|os.O_WRONLY|os.O_NOFOLLOW,0o600)
        try:
            os.write(fd,data)
        finally:
            os.close(fd)
    except OSError:
        pass
    try:
        if select.select([],[2],[],0)[1]:
            os.write(2,data)
    except OSError:
        pass


def close_reader(p):
    """Only clean up the reader we own. Do not signal the calculation group."""
    if p.stdin:
        try:
            p.stdin.close()
        except OSError:
            pass
    try:
        p.wait(timeout=2)
    except subprocess.TimeoutExpired:
        p.terminate()
        p.wait(timeout=4)
    finally:
        p.stdout.close()


class Watch:
    def __init__(self,g,spare):
        self.g=g
        self.name='spare' if spare else 'primary'
        self.address=BUS+('-spare' if spare else '')
        self.halt=None
        self.unsafe=False
        self.until=time.monotonic()+24*3600

    def stop(self,sig,frame):
        self.halt=signal.Signals(sig).name

    def alive(self):
        return self.halt is None and time.monotonic()<self.until

    def stream(self,server,rows,f):
        """One PowerShell lifetime. An invalid feed is never served during retries."""
        g=self.g
        generation=time.monotonic_ns()
        p=subprocess.Popen([g.POWERSHELL,'-NoLogo','-NonInteractive','-NoProfile','-Command',PS],
                           cwd=g.SYSTEM32,stdout=subprocess.PIPE,stdin=subprocess.PIPE,
                           stderr=subprocess.DEVNULL,bufsize=0)
        try:
            event(f'{self.name} generation={generation} reader={p.pid}')
            with selectors.DefaultSelector() as sel:
                sel.register(server,selectors.EVENT_READ)
                sel.register(p.stdout,selectors.EVENT_READ)
                prev=low=None
                last=0
                pending=due=0
                sample=None
                buf=b''
                count=0
                while self.alive():
                    now=time.monotonic_ns()
                    if p.poll() is not None:
                        raise RuntimeError(f'reader exit={p.returncode}')
                    if (pending and now-pending>=FRESH_NS) or (sample and not valid(sample,now)):
                        raise RuntimeError('stale reader')
                    if not pending and now>=due:
                        pending=now
                        if p.stdin.write(b'sample\n')!=7:
                            raise RuntimeError('short request')
                        due=now+2_000_000_000
                    for key,_ in sel.select(.15):
                        if key.fileobj is server:
                            with server.accept()[0] as conn:
                                conn.settimeout(.20)
                                if (sample and (count>=2 or self.unsafe)
                                        and p.poll() is None and valid(sample,time.monotonic_ns())):
                                    try:
                                        conn.sendall((' '.join(map(str,sample))+'\n').encode())
                                    except OSError:
                                        pass
                            continue
                        chunk=os.read(p.stdout.fileno(),128)
                        if not chunk:
                            raise RuntimeError(f'reader EOF exit={p.poll()}')
                        buf+=chunk
                        if len(buf)>64 or not pending:
                            raise ValueError('invalid frame')
                        if b'\n' not in buf:
                            continue
                        parts=buf.split()
                        if (not buf.endswith(b'\n') or buf.count(b'\n')!=1 or len(parts)!=2
                                or not all(v.isdigit() and len(v)<=19 and int(v)<2**63 for v in parts)):
                            raise ValueError('invalid Windows measurement')
                        d,c=map(int,parts)
                        self.unsafe |= d<g.STOP or c<C_MIN
                        sample=Sample(d,c,pending,generation,int(self.unsafe))
                        if not valid(sample,time.monotonic_ns()):
                            raise ValueError('late Windows measurement')
                        buf=b''
                        pending=0
                        count+=1
                        level='BLOCK' if self.unsafe else g.level(d)
                        low=d if low is None else min(low,d)
                        if level!=prev or time.monotonic()-last>=60:
                            fs=os.statvfs(ROOT)
                            rows.writerow([utc(),d,c,VHDX.stat().st_size,fs.f_bavail*fs.f_frsize,
                                           level,low,generation])
                            f.flush()
                            if level!=prev:
                                event(f'{self.name} {level} D={d} C={c} generation={generation}')
                            prev,last,low=level,time.monotonic(),d
        finally:
            close_reader(p)

    def supervise(self):
        for sig in (signal.SIGTERM,signal.SIGINT,signal.SIGHUP):
            signal.signal(sig,self.stop)
        if self.g.level(self.g.probe())!='OK':
            return 75
        BASE.mkdir(exist_ok=True)
        path=BASE/f'host-{os.getpid()}-{time.time_ns()}.csv'
        with socket.socket(socket.AF_UNIX) as server:
            server.bind(self.address)
            server.listen(16)
            server.setblocking(False)
            with path.open('x',newline='') as f:
                rows=csv.writer(f)
                rows.writerow(['utc','D_free','C_free','vhdx_bytes','workspace_fs_free','status',
                               'min_D_window','generation'])
                event(f'{self.name} start ppid={os.getppid()} ledger={path.name}')
                failures=[]
                while self.alive():
                    try:
                        if failures:
                            check=self.g.probe()
                            if check is None:
                                raise RuntimeError('independent probe failed')
                            if check<self.g.STOP:
                                self.unsafe=True
                            event(f'{self.name} independent D={check}')
                        self.stream(server,rows,f)
                    except (OSError,RuntimeError,ValueError,subprocess.SubprocessError) as err:
                        event(f'{self.name} invalid {err!r}')
                        now=time.monotonic()
                        failures=[t for t in failures if now-t<60]+[now]
                        if len(failures)>=5:
                            event(f'{self.name} exhausted restarts')
                            return 75
                        time.sleep(.5*len(failures))
        event(f'{self.name} ended {self.halt or "24h lifetime"}')
        return 0 if self.halt in ('SIGINT',None) else 75


class Checks:
    """Adapt the pinned guard's probe and monitor. Keep its PGID ownership and signalling."""
    def __init__(self,g,reserve):
        self.direct=g.probe
        self.floor=g.WARN+reserve*2**20
        self.g=g
        self.active=False
        self.generation=None
        self.sample=None
        self.hard=False
        self.problem=None
        self.owned=None
        self.vacant=self.attempted=False

    def restore(self):
        """If both sessions vanished during work, own one temporary reader until batch exit."""
        if not self.vacant or not self.active or self.attempted or self.hard:
            return
        self.attempted=True
        try:
            pid=os.fork()
        except OSError as err:
            event(f'temporary reader unavailable {err!r}')
            return
        if pid==0:
            # Foreground, same terminal as the wrapper, separate from the paused job.
            status=75
            try:
                w=Watch(guard(),False)
                w.name='temporary'
                status=w.supervise()
            finally:
                os._exit(status)
        self.owned=pid
        event(f'no host sockets, supervising temporary reader {pid}')

    def close(self):
        if self.owned is not None:
            # Only this single-threaded parent can reap it, so its PID remains reserved.
            try:
                os.kill(self.owned,signal.SIGINT)
            except ProcessLookupError:
                pass
            _,status=os.waitpid(self.owned,0)
            event(f'temporary reader {self.owned} wait={status}')
            self.owned=None

    def probe(self):
        self.vacant=False
        self.sample=None
        self.problem='unavailable'
        try:
            first=current()
            if first.unsafe or first.d<self.g.STOP or first.c<C_MIN:
                self.hard=True
                self.problem='unsafe host capacity'
                return None
            if self.generation is not None and first.generation!=self.generation:
                self.generation=first.generation
                self.problem='reader changed'
                return None
            direct=self.direct()
            if direct is not None and direct<self.g.STOP:
                self.hard=True
                self.problem='unsafe independent capacity'
                return None
            s=current()
        except NoReaders:
            self.vacant=True
            self.problem='both reader sessions absent'
            return None
        except (OSError,ValueError):
            return None
        if s.unsafe or s.d<self.g.STOP or s.c<C_MIN:
            self.hard=True
            self.problem='unsafe host capacity'
            return None
        self.generation=s.generation
        if direct is None or s.generation!=first.generation:
            return None
        free=min(first.d,direct,s.d)
        if not self.active and free<self.floor:
            self.problem='below admission reservation'
            return None
        self.sample=s
        self.problem=None
        return free

    def monitor(self):
        checks=self
        class Recovery(self.g.Monitor):
            """Auto-request continuation only for this guard's transient telemetry pause."""
            def __init__(self):
                super().__init__()
                checks.active=True
                self.began=None
                self.first=None
                self.manual=False

            def check(self,group,free):
                now=time.monotonic_ns()
                if not self.paused and free is not None:
                    return super().check(group,free)
                if not self.paused:
                    # The original monitor must stop the entire group before any retry.
                    cancelled=bool(self.cancel)
                    super().check(group,None)
                    self.began=time.monotonic_ns()
                    event(f'PGID={group} paused {checks.problem}')
                    self.manual=checks.hard or cancelled
                    if not self.manual:
                        checks.restore()
                    return
                if not self.manual and (checks.hard or self.cancel or now-self.began>RETRY_S*10**9):
                    self.manual=True
                    event(f'PGID={group} automatic recovery disabled')
                if not self.manual:
                    checks.restore()
                s=checks.sample
                usable=(free is not None and free>=checks.floor and s and valid(s,now)
                        and s.stamp>self.began and not s.unsafe and s.c>=C_MIN)
                ready=False
                if not usable:
                    self.first=None
                elif self.first is None or self.first.generation!=s.generation:
                    self.first=s
                    event(f'PGID={group} recheck 1 generation={s.generation} sample={s.stamp} Dmin={free} C={s.c}')
                elif s.stamp>self.first.stamp:
                    ready=True
                request=ready and (not self.manual or self.resume) and not self.cancel
                self.resume=bool(request)
                was_requested=self.resume
                super().check(group,free if ready else None)
                if was_requested and not self.paused:
                    event(f'PGID={group} resumed manual={self.manual} generation={s.generation} '
                          f'sample={s.stamp} Dmin={free} C={s.c}')
                    self.began=self.first=None
                    self.manual=checks.hard=False

        return Recovery


def run(g,cmd,reserve):
    checks=Checks(g,reserve)
    free=checks.probe()
    g.log('admission '+g.describe(free)+' reserve MiB='+str(reserve)+' '+(checks.problem or ''))
    if free is None:
        return 75
    if not cmd:
        return 0
    if os.environ.get('CONDA_PREFIX')!=str(PY):
        raise RuntimeError('Activate the project environment for batches')
    os.environ['ACTX_GUARD_PID']=str(os.getpid())
    os.environ['ACTX_RESERVE_MIB']=str(reserve)
    g.Monitor=checks.monitor()
    g.probe=checks.probe
    try:
        return g.main(['--',*cmd])
    finally:
        checks.close()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--watch',action='store_true')
    parser.add_argument('--spare',action='store_true')
    parser.add_argument('--reserve-mib',type=int,default=64)
    parser.add_argument('cmd',nargs=argparse.REMAINDER)
    a=parser.parse_args()
    if a.reserve_mib<0 or (a.watch and a.cmd) or (a.spare and not a.watch):
        parser.error('invalid admission request')
    g=guard()
    if a.watch:
        return Watch(g,a.spare).supervise()
    return run(g,a.cmd[1:] if a.cmd[:1]==['--'] else a.cmd,a.reserve_mib)


if __name__=='__main__':
    sys.exit(main())
