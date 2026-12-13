"""Guarded foreground batches on this WSL installation. See research/storage.md."""
import argparse
import csv
import datetime
import hashlib
import importlib.util
import os
from pathlib import Path
import selectors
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
BUS = "\0act-disk-" + str(os.getuid()) + "-" + hashlib.sha256(str(ROOT).encode()).hexdigest()[:16]
VHDX = Path("/mnt/d/WSL/Ubuntu/ext4.vhdx")
PS = r"""
$ErrorActionPreference='Stop'
$d=[IO.DriveInfo]::new('D:\')
$c=[IO.DriveInfo]::new('C:\')
while ($d.IsReady -and $d.DriveType -eq [IO.DriveType]::Fixed -and $c.IsReady) {
  [Console]::Out.WriteLine(('{0} {1}' -f $d.AvailableFreeSpace,$c.AvailableFreeSpace))
  [Console]::Out.Flush()
  Start-Sleep -Seconds 2
}
exit 2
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


def read_host():
    with socket.socket(socket.AF_UNIX) as client:
        client.settimeout(1.5)
        client.connect(BUS)
        with client.makefile('rb') as f:
            s = f.readline(128)
    d, c, when = map(int, s.split())
    if not (s.endswith(b'\n') and 0 <= time.monotonic_ns()-when < 6_000_000_000
            and 0 <= d < 2**63 and 0 <= c < 2**63):
        raise ValueError("Invalid or stale telemetry")
    return d, c


def watch(g):
    """One live foreground Windows reader. Reject a failed, malformed or stale feed."""
    if g.level(g.probe()) != 'OK':
        return 75
    BASE.mkdir(exist_ok=True)
    with socket.socket(socket.AF_UNIX) as server, selectors.DefaultSelector() as sel:
        server.bind(BUS)
        server.listen(16)
        server.setblocking(False)
        sel.register(server, selectors.EVENT_READ)
        p = subprocess.Popen([g.POWERSHELL, '-NoLogo', '-NonInteractive', '-NoProfile', '-Command', PS],
                             cwd=g.SYSTEM32, stdout=subprocess.PIPE, stdin=subprocess.DEVNULL)
        sel.register(p.stdout, selectors.EVENT_READ)
        old = None
        previous = 0
        stamp = time.monotonic_ns()
        data = b''
        finish = time.monotonic()+24*3600
        buf = b''
        def exit_clean(*_):
            raise KeyboardInterrupt()
        for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
            signal.signal(sig, exit_clean)
        name = BASE / ('host-' + str(os.getpid()) + '-' + str(time.time_ns()) + '.csv')
        try:
            with name.open('x', newline='') as f:
                rows=csv.writer(f)
                rows.writerow(['utc','D_free','C_free','vhdx_bytes','workspace_fs_free','status','min_D_window'])
                low = 1 << 63
                while time.monotonic() < finish:
                    if time.monotonic_ns()-stamp > 6_000_000_000 or p.poll() is not None:
                        raise RuntimeError('Windows host telemetry failed')
                    for key, _ in sel.select(0.5):
                        if key.fileobj is server:
                            with server.accept()[0] as conn:
                                conn.settimeout(.25)
                                if data:
                                    try: conn.sendall(data)
                                    except OSError: pass
                            continue
                        chunk = os.read(p.stdout.fileno(), 512)
                        if not chunk or len(buf+chunk)>1024:
                            raise RuntimeError('No host reading')
                        buf += chunk
                        while b'\n' in buf:
                            line,buf=buf.split(b'\n',1)
                            parts=line.split()
                            if len(parts)!=2 or not all(v.isdigit() and len(v)<=19 for v in parts):
                                raise ValueError('Invalid Windows measurement')
                            d,c=map(int,parts)
                            stamp=time.monotonic_ns()
                            level=g.level(d)
                            low=min(low,d)
                            data=f'{d} {c} {stamp}\n'.encode()
                            if level!=old or time.monotonic()-previous>=60:
                                t=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
                                fs=os.statvfs(ROOT)
                                rows.writerow([t,d,c,VHDX.stat().st_size,fs.f_bavail*fs.f_frsize,level,low])
                                f.flush()
                                if old!=level:
                                    print(t, g.describe(d), 'C free GiB', round(c/GiB,3), 'ledger',name,flush=True)
                                old,previous,low=level,time.monotonic(),d
                            if level=='BLOCK':
                                return 75
        except KeyboardInterrupt:
            return 0
        finally:
            if p.poll() is None:
                p.terminate()
            p.wait(timeout=6)
    return 0


def run(g, cmd, reserve):
    # A launch reservation is in addition to the warning threshold.
    # The independent interlock still makes its own live Windows query on every poll.
    probe = g.probe
    def combined():
        direct = probe()
        try:
            d,c = read_host()
        except (ValueError,OSError):
            return None
        if direct is None or c < 8*GiB:
            return None
        return min(direct,d)
    g.probe = combined
    free = combined()
    g.log('admission '+g.describe(free)+' reserve MiB='+str(reserve))
    if free is None or free < g.WARN + reserve*2**20:
        return 75
    if not cmd:
        return 0
    if os.environ.get('CONDA_PREFIX')!=str(PY):
        raise RuntimeError('Activate the project environment for batches')
    os.environ['ACTX_GUARD_PID']=str(os.getpid())
    os.environ['ACTX_RESERVE_MIB']=str(reserve)
    return g.main(['--',*cmd])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--watch',action='store_true')
    parser.add_argument('--reserve-mib',type=int,default=64)
    parser.add_argument('cmd',nargs=argparse.REMAINDER)
    a=parser.parse_args()
    if a.reserve_mib<0 or (a.watch and a.cmd):
        parser.error('invalid admission request')
    g=guard()
    if a.watch:
        return watch(g)
    return run(g,a.cmd[1:] if a.cmd[:1]==['--'] else a.cmd,a.reserve_mib)


if __name__=='__main__':
    sys.exit(main())
