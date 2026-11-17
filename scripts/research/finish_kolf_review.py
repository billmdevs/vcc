"""Bounded local continuation of one import/fixture and its declared experiment.
No submission or network publication occurs. Exits if the producer dies without
its completion manifest, if the deadline passes, or if the experiment fails.
"""
import argparse,json,os,subprocess,sys,time
from pathlib import Path
from vcc26.provenance import atomic_json

def main(a):
    a.status.parent.mkdir(parents=True,exist_ok=True);deadline=time.monotonic()+a.timeout
    atomic_json(a.status,dict(stage='waiting_for_producer',producer_pid=a.pid,completion=str(a.complete),command=a.command,pid=os.getpid(),timeout_seconds=a.timeout))
    def finished():
        if not a.complete.exists():return False
        state=json.loads(a.complete.read_text())
        if state.get(a.completion_key)=='failed':raise RuntimeError('Producer status records failure')
        return state.get(a.completion_key)=='complete'
    while not finished():
        cmdline=Path(f'/proc/{a.pid}/cmdline')
        try: producer_command=cmdline.read_bytes().replace(b'\0',b' ').decode(errors='replace')
        except FileNotFoundError: producer_command=''
        if a.producer not in producer_command:
            atomic_json(a.status,dict(stage='failed',reason='Producer exited without a completion manifest'));return 1
        if time.monotonic()>deadline:
            atomic_json(a.status,dict(stage='failed',reason='Bounded wait deadline exceeded'));return 1
        time.sleep(20)
    manifest=json.loads(a.complete.read_text())
    if manifest.get(a.completion_key)!='complete':raise ValueError('Invalid completion status')
    atomic_json(a.status,dict(stage='running_experiment',command=a.command,pid=os.getpid()))
    result=subprocess.run(a.command,timeout=3600)
    atomic_json(a.status,dict(stage='complete' if result.returncode==0 else 'failed',returncode=result.returncode,command=a.command))
    return result.returncode
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pid',type=int,required=True);p.add_argument('--producer',required=True);p.add_argument('--complete',type=Path,required=True);p.add_argument('--status',type=Path,required=True);p.add_argument('--timeout',type=int,default=10800);p.add_argument('--completion-key',default='status',choices=['status','stage']);p.add_argument('command',nargs=argparse.REMAINDER)
    a=p.parse_args();a.command=a.command[1:] if a.command and a.command[0]=='--' else a.command
    if not a.command:p.error('Experiment command required')
    sys.exit(main(a))
