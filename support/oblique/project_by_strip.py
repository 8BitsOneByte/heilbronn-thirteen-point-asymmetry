"""Parallelize the same ternary cover by its closed angular strips."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import argparse, json, os, subprocess
home=Path(__file__).resolve().parent
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ranks',nargs='+',type=int,choices=range(7))
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    folder=home/'by-strip'
    folder.mkdir(exist_ok=True)
    groups={}
    for f in args.ranks:
        for a,b in [(270,600),(600,900),(900,1200)]:
            n=(b-a+17)//18
            groups[a,b,f]=[(a+j*(b-a)//n,a+(j+1)*(b-a)//n,f) for j in range(n)]
    def check(job):
        a,b,f=job; path=folder/f'strip-{a}-{b}-{f}.json'
        exe=home/('projection_tiled.exe' if os.name=='nt' else 'projection_tiled')
        r=subprocess.run([str(exe),str(a),str(b),str(f),'3'],capture_output=True,text=True,check=True)
        data=json.loads(r.stdout)
        assert (data['p_lo'],data['p_hi'],data['fixed'],data['roles'],data['strips'],data['charts'],data['open'])==(a,b,f,3,1,84,0)
        path.write_text(json.dumps(data,indent=2)+'\n',encoding='ascii')
        return job,data
    output={}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        # Start difficult small-tilt slabs early.
        jobs=[v for k,L in sorted(groups.items(),key=lambda z:(z[0][0],-z[0][2])) for v in L]
        for future in as_completed([pool.submit(check,j) for j in jobs]):
            j,r=future.result()
            output[j]=r
            for (a,b,f),parts in groups.items():
                if j in parts and all(k in output for k in parts):
                    z=[output[k] for k in parts]
                    record={'p_lo':a,'p_hi':b,'fixed':f,'roles':3,'strips':len(z),'charts':sum(s['charts'] for s in z),
                            'nodes':sum(s['nodes'] for s in z),'open':0,'max_depth':max(s['max_depth'] for s in z)}
                    target=folder/f'tiled-3-{a}-{b}-{f}.json'
                    target.write_text(json.dumps(record,indent=2)+'\n',encoding='ascii')
                    print(target.name,record['nodes'],flush=True)

