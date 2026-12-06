"""Build profile input by exact rational convolution; run direct-convolution C++ verifier."""
from degree_support import *
import subprocess

def main():
    d,p=10,47;D=p*p-1;N=D+p;M=2*D+p
    C=convolve(d,p,M);assert C==coeffs(d,p,M)
    W,U,V=profiles(d,p,C);ans=[]
    for budget,cap,expected in [(8,0,False),(9,2819,False),(9,2820,True)]:
        data=f'{p} {budget} {cap}\n'+''.join(f'{c} {len(A)}\n'+''.join(f'{n} {a}\n' for n,a in A.items()) for c,A in zip((p,N,2*p),(W,U,V)))
        rec=json.loads(subprocess.check_output(['./independent'],input=data,text=True));assert rec['found']==expected
        ans.append(dict(p=p,d=d,budget=budget,max_degree=cap,**rec));print(ans[-1],file=sys.stderr,flush=True)
    print(json.dumps(ans,indent=2,sort_keys=True))
if __name__=='__main__':main()
