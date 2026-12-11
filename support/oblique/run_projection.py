from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse,json,os,subprocess,time
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("roles",type=int,choices=[3,6])
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--tiled",action="store_true")
    args=parser.parse_args()
    home=Path(__file__).resolve().parent
    def replay(task):
        lo,hi,f=task
        started=time.monotonic()
        name="projection_tiled" if args.tiled else "projection_replay"
        program=home/(name+(".exe" if os.name=="nt" else ""))
        proc=subprocess.run([str(program),str(lo),str(hi),str(f),str(args.roles)],capture_output=True,text=True)
        if proc.returncode not in (0,3): raise RuntimeError(proc.stderr)
        record=json.loads(proc.stdout)
        prefix="tiled" if args.tiled else "projection"
        target=home/f"{prefix}-{args.roles}-{lo}-{hi}-{f}.json"
        target.write_text(json.dumps(record,indent=2)+"\n",encoding="ascii")
        print(f"{target.name} {proc.returncode} {time.monotonic()-started:.1f}s",flush=True)
        if record["open"]: raise RuntimeError("Unresolved cells")
    bins=[(270,600),(600,900),(900,1200)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(replay,[(lo,hi,f) for f in range(7) for lo,hi in bins]))

