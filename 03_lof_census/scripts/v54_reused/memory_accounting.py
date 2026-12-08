"""Read cgroup-enforced memory categories, peaks and reclaim/OOM counters."""
import atexit
import threading
import time
from pathlib import Path
from common import write_json

def discover():
    paths=[]
    for line in Path('/proc/self/cgroup').read_text().splitlines():
        _,controllers,relative=line.split(':',2)
        if controllers and 'memory' not in controllers.split(','):continue
        root=Path('/sys/fs/cgroup')/('memory' if controllers else '')
        p=root/relative.lstrip('/')
        for _ in range(3):
            if p.exists() and p!=root and p not in paths:paths.append(p)
            if p.name.startswith('job_'):break
            p=p.parent
    return paths

def snapshot(paths):
    result={}
    for p in paths:
        row={}
        for name in ('memory.current','memory.peak','memory.max','memory.stat','memory.events','memory.events.local',
                     'memory.usage_in_bytes','memory.max_usage_in_bytes','memory.limit_in_bytes','memory.failcnt','memory.oom_control'):
            f=p/name
            try:text=f.read_text().strip()
            except (FileNotFoundError,PermissionError):continue
            if '\n' in text or ' ' in text:
                row[name]={k:int(v) for k,v in (line.split() for line in text.splitlines())}
            else:row[name]=int(text) if text.isdigit() else text
        result[str(p)]=row
    return result

class MemoryMonitor:
    def __init__(self,path,interval=1.):
        self.path=path;self.interval=interval;self.paths=discover();self.samples=[]
        self.stop=threading.Event();self.finished=False;self.started=time.monotonic()
    def mark(self,label):
        self.samples.append(dict(seconds=time.monotonic()-self.started,phase=label,cgroups=snapshot(self.paths)))
    def start(self):
        self.mark('start')
        def poll():
            while not self.stop.wait(self.interval):self.mark('sample')
        self.thread=threading.Thread(target=poll,daemon=True);self.thread.start();atexit.register(self.finish)
    def finish(self):
        if self.finished:return
        self.finished=True;self.stop.set();self.thread.join();self.mark('finish')
        write_json(self.path,dict(method='read-only cgroup v1/v2 counters; one-second category sampling plus kernel peak',
                                 available=bool(self.paths),samples=self.samples))
