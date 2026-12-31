"""Sensitivity ladder, false positives, pseudogene contamination, transgene naming. Slow; needs no network."""
import os,sys,tempfile; sys.path.insert(0,os.path.join(os.path.dirname(__file__),".."))
import numpy as np
from mtscout import sample as S, simulate as M
from mtscout.reference import load,revcomp
from mtscout.annotate import Databases
ref=load("mouse"); db=Databases(ref); rng=np.random.default_rng(5); T=tempfile.mkdtemp(); wt=M.mutate(ref)
def run(name,mols,depth,extra=(),fa=None,**o):
    p=f"{T}/{name}"; M.write(p,M.reads(mols,depth,ref.L,rng,extra=extra),rng)
    return S.analyse_reads(dict(id=name,r1=p+"_R1.fastq.gz",r2=p+"_R2.fastq.gz"),ref,db,{**S.DEFAULTS,**o},extra=fa)
print("SNV and small-indel ladder: 100 SNVs + 30 indels, level, depth, SNVs found, indels found, false calls")
for level in (.01,.02,.05,.1):
    for depth in (500,2000):
        # spread mutations over 10 molecule types so neighbours do not share reads
        pos=np.sort(rng.choice(np.arange(100,16200,60),130,replace=False)); rng.shuffle(pos); sn=[int(p) for p in pos[:100]]; ind=[int(p) for p in pos[100:]]
        ts={"A":"G","G":"A","C":"T","T":"C"}; mols=[]; ex=set()
        k=M.mutate(ref,snvs=[(p,ts[ref.seq[p-1]]) for p in sn],dels=[(p,int(1+i%12)) for i,p in enumerate(ind[:15])],inss=[(p,"ACGTTGCATCGA"[:1+i%12]) for i,p in enumerate(ind[15:])])
        r=run("l",[(wt,1-level),(k,level)],depth,min_het=level/3)
        v=[x for x in r["variants"] if x["pass"]]; S1={x["pos"] for x in v if x["type"]=="SNV"}; I=[x for x in v if x["type"]!="SNV"]
        fi=sum(any(abs(x["pos"]-p)<=12 for x in I) for p in ind); fp=len(S1-set(sn))+sum(not any(abs(x["pos"]-p)<=12 for p in ind) for x in I)
        print(f"  {level:.0%} {depth}x: {len(S1&set(sn))}/100 {fi}/30 false {fp}")
print("Wild type, 5 libraries at 2000x, reporting from 0.5%:",[sum(x["pass"] for x in run("w",[(wt,1)],2000,min_het=.005)["variants"]) for _ in range(5)])
# the chr1 pseudogene, rebuilt from its listed differences, at about 5% of mtDNA depth
import re
def numt(chrom,start):
    for l in open(os.path.join(os.path.dirname(__file__),"../mtscout/data/numt_mouse.tsv")).read().split("\n")[1:]:
        c=l.split("\t")
        if c[0]==chrom and c[1]==start:
            a,b=int(c[4]),int(c[5]); s=list(ref.seq)
            for v in c[8].split(","):
                if m:=re.match(r"(\d+)([ACGT])>([ACGT])",v): s[int(m[1])-1]=m[3]
                elif m:=re.match(r"(\d+)ins([ACGT]+)",v): s[int(m[1])-1]+=m[2]
                elif m:=re.match(r"(\d+)del(\d+)",v): s[int(m[1])-1:int(m[1])-1+int(m[2])]=[""]*int(m[2])
            return "".join(rng.choice(list("ACGT"),1000))+"".join(s[a-1:b])+"".join(rng.choice(list("ACGT"),1000))
r=run("n",[(wt,1)],1000,extra=[(numt("1","24650616"),50),(numt("2","22587288"),50)],min_het=.01)
import collections
print("Pseudogene contamination at 5%: accepted",[x["name"] for x in r["variants"] if x["pass"]],"rejected",len([x for x in r["variants"] if not x["pass"]]),collections.Counter(f for x in r["variants"] for f in x["filter"].split(";")),"SV",[(s["type"],s["name"],s["reads"]) for s in r["svs"] if s["pass"]])
tg="".join(rng.choice(list("ACGT"),900)); open(T+"/t.fa","w").write(">my_transgene\n"+tg+"\n")
r=run("t",[(wt,.8),(M.mutate(ref,sv=("foreign",4000,tg)),.2)],500,fa=T+"/t.fa"); print("Transgene:",[(s["type"],s["name"],s["detail"],round(s["af"],3)) for s in r["svs"]])
ok=0; det=[]
for i in range(24):
    n=int(np.exp(rng.uniform(np.log(60),np.log(7000)))); a=int(rng.integers(1,ref.L+1)); b=(a+n-2)%ref.L+1; k=["del","dup","inv"][i%3]
    r=run("r",[(wt,.97),(M.mutate(ref,sv=(k,a,b)),.03)],1500); want={"del":"deletion","dup":"tandem_duplication","inv":"inversion"}[k]
    c=[s for s in r["svs"] if s["pass"]]; hit=[s for s in c if s["type"]==want and abs(s["size"]-n)<=25]; ok+=bool(hit); det.append((k,a,n,[(s["type"],s["size"],round(s["af"],3)) for s in c] if not hit or len(c)>1 else "ok"))
print("Random rearrangements at 3%, 1500x:",ok,"/24",[d for d in det if d[3]!="ok"])
