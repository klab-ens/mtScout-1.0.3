"""Recovery of planted mutations. Run: python tests/bench.py"""
import sys,os,time,tempfile
sys.path.insert(0,os.path.join(os.path.dirname(__file__),".."))
import numpy as np
from mtscout import sample as S, simulate as M
from mtscout.reference import load, revcomp
from mtscout.annotate import Databases
ref=load("mouse"); db=Databases(ref); rng=np.random.default_rng(3); tmp=tempfile.mkdtemp()
b=lambda p: {"A":"G","G":"A","C":"T","T":"C"}[ref.seq[p-1]]
nov="".join(rng.choice(list("ACGT"),400))
def go(name,mols,depth=1000,extra=(),plat="short",show=True,**o):
    p=f"{tmp}/{name}"; t=time.time()
    if plat=="short": M.write(p,M.reads(mols,depth,ref.L,rng,extra=extra),rng); s=dict(id=name,r1=p+"_R1.fastq.gz",r2=p+"_R2.fastq.gz")
    else: M.long_reads(p,mols,depth,ref.L,rng,err={"ont":.03,"hifi":.002}[plat]); s=dict(id=name,r1=p+".fastq.gz")
    t=time.time(); r=S.analyse_reads(s,ref,db,{**S.DEFAULTS,**o})
    if show:
        print(f"== {name} [{r['platform']}] depth {r['qc']['mean_depth']:.0f} {time.time()-t:.0f}s | "+", ".join(f"{v['name']}={v['af']:.3f}" for v in r["variants"] if v["pass"]))
        for v in r["svs"]: print("    ",v["type"],v["name"],v["size"],f"af={v['af']:.3f} n={v['reads']} hom={v['hom']}",v["filter"],v["detail"][:90])
    return r
if __name__=="__main__":
    wt=M.mutate(ref); m=lambda **k:M.mutate(ref,**k)
    sn=[(5024,"T"),(16290,b(16290)),(5,b(5)),(9000,b(9000)),(12000,b(12000))]
    go("wt",[(wt,1)],3000)
    go("snv5",[(wt,.95),(m(snvs=sn),.05)],2000)
    go("small",[(wt,.8),(m(snvs=[(3000,b(3000))],dels=[(6000,1),(8650,9)],inss=[(13885,"C"),(4100,"GATTACA"),(9820,"A")]),.2)],1000)
    S_={"del4696":("del",7759,12454),"del_ori":("del",15900,300),"dup":("dup",2000,3500),"dup_dloop":("dup",15500,200),"dup60":("dup",5400,5459),"del80":("del",4200,4279),"inv":("inv",6000,9000),"inv300":("inv",10000,10299),"inv_ori":("inv",16000,400),"move":("move",3000,3900,11000),"copy":("copy",7000,7800,13000),"foreign":("foreign",10500,nov)}
    for k,v in S_.items(): go(k,[(wt,.9),(m(sv=v),.1)],1000)
    go("del1pct",[(wt,.99),(m(sv=("del",7759,12454)),.01)],3000)
    for pl in ("ont","hifi"):
        for k in ("del4696","dup","inv","move","copy","foreign","dup60"): go(f"{pl}_{k}",[(wt,.7),(m(sv=S_[k]),.3)],200,plat=pl)
    print("ASSEMBLIES")
    for k,v in S_.items():
        q=m(sv=v,snvs=[(5024,"T")]); c=5000; q=q[c:]+q[:c]
        if k in("inv","copy"): q=revcomp(q)
        r=S.analyse_contig(dict(id=k,r1=k),k,q,ref,db,S.DEFAULTS)
        print(k,v[:4] if v[0]!="foreign" else v[:2],"->",[(x["type"],x["name"],x["size"],x["detail"][:60]) for x in r["svs"]],[v["name"] for v in r["variants"]][:6])
