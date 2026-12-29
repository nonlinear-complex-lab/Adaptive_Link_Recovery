import sys,os,csv
from multiprocessing import Pool
sys.path.append('../extra')
os.environ['NET_SPECIALIZED']='1'
from integrate import run
pol=['C','H','disconnected','detour','thinning']
def one(s):
    return [(s,rule,k+1,*row) for code,rule in enumerate(pol) for k,row in enumerate(run('modules',s,code,1)[0])]
if __name__=='__main__':
    with Pool(int(os.getenv("WORKERS",6))) as pool:
        with open('blocks.csv','w') as f:
            w=csv.writer(f)
            w.writerow('seed,policy,block,Q,cuts,reviews,accel,caps,eligible_dis,issued_dis,eligible_det,issued_det'.split(','))
            for j,rows in enumerate(pool.imap(one,range(871000,871096))):
                w.writerows(rows)
                if not (j+1)%8:print(j+1,flush=True)

