"""Exact branch and bound over all strict mod-p coordinate jets.
Each active profile coefficient forces a distinct Artin-Hasse chain.
Proof of profile support characterization in NOTE.md.
"""
from degree_support import *
import time

def search(d,p,limit=2_000_000,max_degree=None):
    start=time.monotonic();D=p*p-1;N=D+p;M=2*D+p
    W,U,V=profiles(d,p,coeffs(d,p,M));profiles0=(W,U,V);caps=(p,N,2*p)
    lead=[min(A) for A in profiles0];lengths=[cap-n for cap,n in zip(caps,lead)]
    # only offsets <= p-2 appear; thus powers H^e depend on e mod p
    H=[1]+[0]*max(lengths)
    data=[[(n-lead[i],n%p,a) for n,a in A.items()] for i,A in enumerate(profiles0)]
    exps=sorted({n for A in data for j,n,a in A})
    powercoef={e:[1]+[0]*(len(H)-1) for e in exps}
    inverses=[0]+[pow(i,-1,p) for i in range(1,len(H))]
    bestrec=solve(d,p);best=bestrec['minimum_terms_at_minimum_degree'];witness=[0]*len(H)
    for i,c in bestrec['phi'].items():witness[int(i)-1]=c
    nodes=0; leaves=0; cut=0;complete=True
    def dfs(j,cost):
        nonlocal best,witness,nodes,leaves,cut,complete
        nodes+=1
        if nodes>limit:complete=False;return
        if cost>=best:cut+=1;return
        if j==len(H):
            best=cost;witness=H.copy();leaves+=1;return
        # compute each H^e's coefficient at j with H_j=0
        bases={e:sum(((e+1)*i-j)*H[i]*powercoef[e][j-i] for i in range(1,j) if H[i]) * inverses[j]%p for e in exps}
        roots={}
        active=0
        for i,A in enumerate(data):
            if j>lengths[i]:continue
            active+=1
            val=(sum(a*(bases[e] if k==0 else powercoef[e][j-k]) for k,e,a in A if k<=j))%p
            root=-val*pow(lead[i]*profiles0[i][lead[i]]%p,-1,p)%p
            roots[root]=roots.get(root,0)+1
        # All coefficients not cancelling a profile have identical immediate cost,
        # but may affect later coefficients: enumerate them, never identify them.
        # High second-layer terms below 2D require correction in that very degree.
        # Above max_degree such coefficients must vanish. The last k=2p is
        # deliberately not constrained: this gives a valid relaxed lower bound.
        permitted=range(p)
        if max_degree is not None and j<=lengths[2] and lead[2]+j<2*p and p*(lead[2]+j)>max_degree:
            val=sum(a*(bases[e] if k==0 else powercoef[e][j-k]) for k,e,a in data[2] if k<=j)%p
            root=-val*pow(lead[2]*profiles0[2][lead[2]]%p,-1,p)%p
            permitted=(root,)
        for h in sorted(permitted,key=lambda h:(-roots.get(h,0),h)):
            nc=cost+active-roots.get(h,0)
            if nc>=best:cut+=1;continue
            H[j]=h
            for e in exps:powercoef[e][j]=(bases[e]+e*h)%p
            dfs(j+1,nc)
            if not complete:return
        H[j]=0
    dfs(1,3)
    out=[compose(A,witness,cap,p) for A,cap in zip(profiles0,caps)]
    assert sum(map(len,out))==best
    return dict(d=d,p=p,max_degree=max_degree,degree_optimal_terms=bestrec['minimum_terms_at_minimum_degree'],global_terms=best,complete=complete,nodes=nodes,pruned=cut,improved_leaves=leaves,phi={i+1:a for i,a in enumerate(witness) if a},profiles=out)
if __name__=='__main__':
    d,p=map(int,sys.argv[1:3]);lim=int(sys.argv[3]) if len(sys.argv)>3 else 2_000_000
    cap=int(sys.argv[4]) if len(sys.argv)>4 else None
    print(json.dumps(search(d,p,lim,cap),indent=2,sort_keys=True))
