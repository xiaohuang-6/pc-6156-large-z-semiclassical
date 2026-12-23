import numpy as np
import scipy.linalg as la
import scipy.special as sp
import scipy.sparse as sparse
import scipy.sparse.linalg as sla
import os,json,sys,time,multiprocessing as mp
pc=6156
id=int(sys.argv[1]);sm=len(sys.argv)>3
def sample(j):
 rng=np.random.default_rng([pc,id,j])
 return j,work(j,rng)
def finish(n):
 fn=sys.argv[2]
 def dump():
  with open(fn+'.part','w') as f:json.dump(dict(pc=pc,task=id,target=n,samples=rows),f,allow_nan=False,default=lambda x:x.tolist())
  os.replace(fn+'.part',fn)
 rows={};last=time.time()
 if sm:
  j,y=sample(0); rows[j]=y
 else:
  with mp.get_context('fork').Pool(min(n,{4355:8,5460:32,4490:48,1965:16,2612:16}.get(pc,128))) as pool:
   for j,y in pool.imap_unordered(sample,range(n),chunksize=1):
    rows[j]=y
    if len(rows)==1 or time.time()-last>600:dump();last=time.time()
 dump()
def work(j,rng):
 # Zr radial variable. Unscreened closed shells or uniform fractional valence shell.
 if pc==7045:
  N=2+j%13
  Z=sum(2*n*n for n in range(1,N+1))
 else:
  M=128*2**(id//2);Z=M+j+1
  N=1
  while sum(2*n*n for n in range(1,N+1))<Z:N+=1
 if sm:N=2;Z=10
 s=96 if sm else (512*(id+2) if pc==7045 else [1024,4096][id%2])
 t=(np.arange(s)+.5)/s;X=4*(N+2)**2
 x=X*t*t;dx=2*X*t/s
 f=(Z-sum(2*n*n for n in range(1,N)))/(2*N*N)
 orb=[];D=np.zeros(s);err=0.
 for n in range(1,N+1):
  for l in range(n):
   z=2*x/n
   R=2/n**2*np.exp(.5*(sp.gammaln(n-l)-sp.gammaln(n+l+1)))*np.exp(-z/2)*z**l*sp.eval_genlaguerre(n-l-1,2*l+1,z)
   p=R*x*np.sqrt(dx);err=max(err,abs(p@p-1));p/=la.norm(p)
   w=(2*l+1)*(f if n==N else 1.)
   orb.append((l,p,w));D+=2*w*p*p
 lda=-.75*(3/np.pi)**(1/3)*Z*np.sum(D*(D/(4*np.pi*x*x*dx))**(1/3))
 u,v=sp.roots_legendre(2*N+1);P=np.array([sp.eval_legendre(k,u) for k in range(2*N)])
 # x powers normalized by multiples of n to avoid excessive values
 A=np.array([(x/N)**k for k in range(2*N)])
 ex=0.
 for i,(l,p,w) in enumerate(orb):
  for h,(m,q,b) in enumerate(orb[:i+1]):
   g=p*q
   for k in range(abs(l-m),l+m+1,2):
    c=.5*np.dot(v,P[l]*P[m]*P[k])
    F=np.sum(g/x*(2*np.cumsum(g*A[k])/A[k]-g))
    ex-=(1+(h!=i))*w*b*c*F*Z
 data=dict(Z=Z,N=N,s=s,ex=ex,lda=lda,remainder_over_Z=(ex-lda)/Z,norm_error=err)
 if pc==6156:
  a=Z/M
  data.update(M=M,weight=np.exp(-1/((a-1)*(2-a))) if 1<a<2 else 0.)
 return data
finish(13 if pc==7045 else 128*2**(id//2)-1)
