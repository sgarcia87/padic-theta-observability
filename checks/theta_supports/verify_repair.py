from fractions import Fraction as Q
import json
from series import input_B,shift,der,divide,add

def F(p,d,N):
 b=[Q(0)]*(N+1); z=Q(1,d-1)
 for n in range(d,N+1,d):
  b[n]=z/n; z*=Q(n+d//2-1,n+d-1)
 return b
def compose_exact(f,u,N):
 v=[1]
 r=[Q(0)]*(N+1)
 active=[(k,z) for k,z in enumerate(u) if z]
 for j,b in enumerate(f):
  if b:
   for i,x in enumerate(v):r[i]+=b*x
  if j==N:break
  a=[0]*(N+1)
  for i,x in enumerate(v):
   if x:
    for k,z in active:
     if i+k<=N:a[i+k]+=x*z
  v=a
 return r
def delta(p,B):
 a=[v%p for v in B]
 for n in range(1,p+1):
  assert B[n]%p==0
  if n*p<len(a):a[n*p]=(a[n*p]-B[n]//p)%p
 return a
def make_change(p,src,target):
 N=len(src)-1
 U=[0]*(N+1)
 for _ in range(20):
  err=add(target,shift(src,U,p,N),p,N,-1)
  if not any(err): return U
  h=divide(err,shift(der(src),U,p,N),p,N-p)
  assert not any(h[:2]) and any(h)
  U=add(U,h,p,N)
 raise RuntimeError('Newton did not converge')
def v(n,p):
 if not n:return 10**9
 t=0
 while n%p==0:n//=p;t+=1
 return t
def vq(a,p):return v(a.numerator,p)-v(a.denominator,p)
def check(p,d,other):
 e=p+1;D=p*p-1;N=D+p;q=2*p
 B=input_B(p,d,N,p*p); base=delta(p,B); H=base[e]
 desired=[0]*(N+1);desired[e]=H;desired[q]=1
 for n in other:desired[n]=2%p
 old=make_change(p,base,desired)
 G=shift(B,old,p*p,N); assert delta(p,G)==desired
 fixed=desired.copy();fixed[q]=0
 beta=make_change(p,desired,fixed)
 c=(-pow(e*H,-1,p))%p
 assert beta[p]==c and not any(beta[:p])
 corrected=shift(G,beta,p*p,N)
 assert delta(p,corrected)==fixed
 # A single-term move kills coefficient 2p but may change later terms.
 direct=[0]*(N+1);direct[p]=c
 mod_only=shift(desired,direct,p,N)
 assert mod_only[:q]==desired[:q] and not mod_only[q]
 # A perturbation starting above degree p cannot affect degree 2p.
 late=[0]*(N+1);late[p+1]=1
 assert shift(desired,late,p,N)[q]==1
 ans=dict(p=p,d=d,original=[i for i,x in enumerate(desired) if x],
         repaired=[i for i,x in enumerate(fixed) if x],
         beta_first_changed_degree=p,beta_coefficient_mod_p=c,
         coefficients_of_beta=sum(x!=0 for x in beta),
         extra_changes_if_only_one_coordinate_monomial=[j for j in range(q+1,N+1) if mod_only[j]!=fixed[j]],
         degree_before=max(j for j,x in enumerate(desired) if x and (j%p or j==q)),
         degree_after=max(j for j,x in enumerate(fixed) if x and j%p))
 if not other:
  assert [(i,x) for i,x in enumerate(beta) if x]==[(p,c),(p*p-p+1,(-c)%p)]
  assert [i for i in range(q+1,N+1) if mod_only[i]!=fixed[i]]==[p*p+1]
  ans['beta_nonleading_terms']={i:x for i,x in enumerate(beta) if x}
 if (p,d)==(7,4) and not other:
  L=2*p*p
  # Compute on the actual theta, not an abstract assignment of ghost coefficients.
  u=old[:];u[1]=1
  g=compose_exact(F(p,d,L),u,L)
  assert (p*g[q]).denominator%p
  w2=Q(1); w14=g[q]-w2**p/p; w98=g[L]-w2**(p*p)/(p*p)-w14**p/p
  assert q+D*vq(w14,p)>=q and L+D*vq(w98,p)==2
  # At 2p^3 other terms have positive valuation by the all-order bound.
  ans.update(exact_c14=str(g[q]), correct_counterterm='c14 * pi^14 * a^14',
             ghost_valuations={'2':2,'14':q+D*vq(w14,p),'98':2,'686':2*p-D},
             nonintegral_coefficient_degree=2*p**3)
 return ans

out=[check(p,d,S) for p,d in [(7,4),(11,6),(17,6),(23,4),(23,6),(23,8),(23,12)]
     for S in [[],[3*p,p*p,p*p+p-1]]]
print(json.dumps(out,indent=2))
