import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(__file__),".."))
import numpy as np
from mtscout import sample as S, simulate as M, events as E
from mtscout.reference import load,revcomp
from mtscout.annotate import Databases
rng=np.random.default_rng(9)
W={"del":"deletion","dup":"tandem_duplication","inv":"inversion","move":"translocation","copy":"insertional_duplication"}
for sp in("mouse","human"):
    ref=load(sp);db=Databases(ref);al=E.Aligner(ref,"asm");L=ref.L;t={k:[0,0] for k in W};bad=[]
    for i in range(300):
        k=list(W)[i%5]; n=int(np.exp(rng.uniform(np.log(120),np.log(7000 if i%5<3 else 3000)))); a=int(rng.integers(1,L+1)); b=(a+n-2)%L+1
        sv=(k,a,b) if i%5<3 else (k,a,b,(b+int(rng.integers(300,L-n-300))-1)%L+1)
        q=M.mutate(ref,sv=sv); r=int(rng.integers(len(q))); q=q[r:]+q[:r]; q=revcomp(q) if i%2 else q
        try: s=S.analyse_contig(dict(id="x",r1="x"),"x",q,ref,db,S.DEFAULTS,al=al)["svs"]
        except Exception as e: s=[]; print("EXC",sv,repr(e))
        ok=len(s)==1 and s[0]["type"]==W[k] and (abs(s[0]["size"]-n)<=30 or k=="move")
        t[k][0]+=ok;t[k][1]+=1
        if not ok: bad.append((sv,n,r,[(x["type"],x["name"],x["size"]) for x in s]))
    print(sp,t); [print("  ",b) for b in bad[:14]]
