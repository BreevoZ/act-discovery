"""Opt-in live Windows restart check. Invoke with the outer project guard, not pytest."""
import os
from pathlib import Path
import sys
import time

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import guarded as m


def check():
    g=m.guard()
    parent=int(os.environ['ACTX_GUARD_PID'])
    if b'scripts/guarded.py' not in Path(f'/proc/{parent}/cmdline').read_bytes():
        raise RuntimeError('Needs the real outer guard')
    # Leave the real Windows sockets alone. Our child uses a dedicated address.
    m.BUS+='-probe-'+str(os.getpid())
    watch=m.Watch(g,False)
    watch.name='test'
    watch.until=time.monotonic()+27
    real=m.PS
    def transient(*args):
        # Only the first read-only PowerShell process ends prematurely with code 0.
        try:
            return m.Watch.stream(watch,*args)
        finally:
            m.PS=real
    watch.stream=transient
    m.PS=real.replace("  if (-not $d.IsReady", "  if ((++$k) -eq 5) { exit 0 }\n  if (-not $d.IsReady")
    if m.PS==real:
        raise RuntimeError('Review probe change')
    child=os.fork()
    if child==0:
        sys.exit(watch.supervise())
    m.PS=real
    try:
        old=None
        missing=False
        while watch.alive():
            try:
                sample=m.current()
            except (ValueError,OSError):
                missing|=old is not None
                time.sleep(.1)
                continue
            assert not sample.unsafe and sample.d>=g.WARN and sample.c>=m.C_MIN
            if old is None:
                old=sample.generation
            elif old!=sample.generation:
                direct=g.probe()
                assert missing and direct is not None and direct>=g.WARN
                assert m.current().generation==sample.generation
                print(f'PASS gap={missing} generations={old},{sample.generation} D={sample.d} C={sample.c} independent={direct}')
                return
            time.sleep(.1)
        raise RuntimeError('No verified replacement')
    finally:
        # Unreaped child, so this PID cannot be reused.
        try:
            os.kill(child,m.signal.SIGINT)
        except ProcessLookupError:
            pass
        status=os.waitpid(child,0)[1]
        if status:
            raise RuntimeError(f'Watch test child status {status}')


def lost_sessions():
    """Drive the real guard with both test sockets absent. Record, never deliver, job signals."""
    g=m.guard()
    delivered=[]
    g.send=lambda group,sig: delivered.append(sig)
    c=m.Checks(g,32)
    monitor=c.monitor()()
    try:
        assert c.probe() is None and c.vacant and not c.attempted
        monitor.check(0,None)
        assert monitor.paused and c.owned and delivered==[m.signal.SIGSTOP]
        timeout=time.monotonic()+23
        while time.monotonic()<timeout and monitor.paused:
            time.sleep(1)
            monitor.check(0,c.probe())
        assert not monitor.paused and delivered[-1]==m.signal.SIGCONT
        print('PASS recovered missing supervisors under independent guard, temporary PID',c.owned)
    finally:
        c.close()


if __name__=='__main__':
    check()
    lost_sessions()
