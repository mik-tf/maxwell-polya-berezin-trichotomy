# Independent double-precision cross-check of roots.tsv (evidence only, not part of the proof).
import math,sys
f=sys.argv[1]; rows=[l.split() for l in open(f) if l[0] not in '#lt' or l.startswith('TE') or l.startswith('TM')]
print(len(rows),rows[0],rows[-1])
def psi(L,x):
    a,b=math.sin(x),math.sin(x)/x-math.cos(x)
    if L==0:return a,math.cos(x)
    for l in range(1,L): a,b=b,(2*l+1)/x*b-a
    return b,a-L/x*b
def bis(g,a,b):
    fa=g(a)
    for _ in range(45):
        m=(a+b)/2; fm=g(m)
        if (fm>0)==(fa>0): a=m
        else: b=m
    return (a+b)/2
K=220.;R=[]
for l in range(1,220):
    x=max(math.sqrt(l*(l+1)),.5); p=psi(l,x)
    while x<K:
        y=min(x+.4,K); q=psi(l,y)
        for t in (0,1):
            if (p[t]>0)!=(q[t]>0): R.append((bis(lambda z:psi(l,z)[t],x,y),2*l+1,t))
        x,p=y,q
R.sort(); print("count",len(R),sum(r[2]==0 for r in R),sum(r[2]==1 for r in R))
N=S=0;best=(9,0);C=8/(45*math.pi)
for i,(r,m,t) in enumerate(R):
    N+=m;S+=m*r*r; lo=r*r; hi=R[i+1][0]**2 if i+1<len(R) else K*K
    for lam in (lo,hi,min(max(5*S/(3*N),lo),hi)):
        best=min(best,(1-(N*lam-S)/(C*lam**2.5),lam**.5))
print("N",N,"min",best)
A=sorted((int(r[3])/2**32,2*int(r[0])+1,int(r[1]=='TM')) for r in rows)
print("max |float root - bracket|",max(abs(a[0]-b[0]) for a,b in zip(A,R)),"labels equal",all(a[1:]==b[1:] for a,b in zip(A,R)))
