from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse, json, os, subprocess, time
here=Path(__file__).resolve().parent
ranges=[(450,800),(800,1200),(1200,1600),(1600,2000)]
def run(chart):
    lo,hi,f=chart
    prefix='direct' if options.three else 'cover'
    program='direct_cover' if options.three else 'oblique_cover'
    target=here/f"{prefix}-{lo}-{hi}-{f}.json"
    started=time.monotonic()
    args=[str(here/(program+('.exe' if os.name=='nt' else ''))),str(lo),str(hi),str(f)]
    result=subprocess.run(args,capture_output=True,text=True)
    if result.returncode not in (0,3): raise RuntimeError(result.stderr)
    data=json.loads(result.stdout)
    target.write_text(json.dumps(data,indent=2)+'\n',encoding='ascii')
    print(f"{lo}-{hi}, f={f}, nodes={data['nodes']}, open={data['open']}, seconds={time.monotonic()-started:.1f}",flush=True)
    if data['open']: raise RuntimeError("Unresolved cells")
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument("--three",action="store_true")
    parser.add_argument("--workers",type=int,default=6)
    options=parser.parse_args()
    with ThreadPoolExecutor(max_workers=options.workers) as pool:
        list(pool.map(run,[(lo,hi,f) for f in range(7) for lo,hi in ranges]))

