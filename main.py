import json,os
from math import*
def M(a):
 b=sorted(a);n=len(b);return(b[n//2]+b[(n-1)//2])/2
def O(X,y):
 p=len(X[0]);Z=list(zip(*X));A=[[sum(u*v for u,v in zip(Z[i],Z[j]))for j in range(p)]+[sum(u*v for u,v in zip(Z[i],y))]for i in range(p)]
 for c in range(p):
  k=max(range(c,p),key=lambda r:abs(A[r][c]));A[c],A[k]=A[k],A[c]
  if abs(A[c][c])<1e-12:return 1e18
  for r in range(p):
   if r!=c:
    f=A[r][c]/A[c][c]
    for d in range(c,p+1):A[r][d]-=f*A[c][d]
 q=[A[i][p]/A[i][i]for i in range(p)]
 return sum((b-sum(x*z for x,z in zip(q,r)))**2 for r,b in zip(X,y))
def S(t,v):
 n=len(t);y=[log(max(x,1e-9))for x in v];s=sorted(y);a=[*range(n)]
 for g in sorted(range(n-1),key=lambda i:s[i]-s[i+1]):
  if s[g+1]-s[g]<=.4:break
  if n-g-1<4:continue
  q=''.join('L' if y[i]<=s[g] else 'H' for i in range(n))
  if max(v[i] for i in range(n) if y[i]<=s[g])<=.25 or('LH' in q and'HL' in q):
   a=[i for i in range(n) if y[i]>s[g]];break
 A=[t[i]for i in a];B=[y[i]for i in a];m=len(A)
 if m<15 or A[-1]-A[0]<14:return'insufficient_data',None
 G=[len(x:=B[max(0,i-3):i]+B[i+1:i+4])<2 or abs(B[i]-M(x))<=1 for i in range(m)]
 t2=[A[i]for i in range(m)if G[i]];y2=[B[i]for i in range(m)if G[i]];n2=len(t2);k=max(6,min(15,n2//4));b0=M(y2[:k])
 s0=1.4826*M([abs(x-b0)for x in y2[:k]])or .05
 sm=[M(y2[max(0,i-2):min(n2,i+3)])for i in range(n2)]
 T=None;j=n2-1
 if y2[j]>b0+.25:
  while j and y2[j-1]>b0+.25:j-=1
  if 2<=n2-j<=5 and M(y2[j:])-b0>.3:
   w=(t2[j-1]+t2[j])/2 if j else t2[j]
   if t2[-1]-w<7 and not(j>6 and M(y2[:j-1])>M(y2[j:])-.2):T=t2[j]
 p=max(range(n2),key=lambda i:sm[i])
 if sm[p]-b0>.3:
  i0=p
  while i0 and sm[i0-1]>b0+.25:i0-=1
  i1=p
  while i1+1<n2 and sm[i1+1]>b0+.25:i1+=1
  if i1-i0+1>=3 and t2[i1]-t2[i0]>=2:
   F=y2[i1+1:i1+11]
   if len(F)>=4 and abs(M(F)-b0)<.3:return'spike_recovery',(t2[i0]+t2[i0-1])/2 if i0 else t2[i0]
 N=min(25,n2);G=[]
 for b in range(N):
  c=b*n2//N;d=(b+1)*n2//N
  if d>c:G.append((M(t2[c:d]),M(y2[c:d]),d-c))
 nb=len(G);u=[g[0]for g in G];e=[g[1]for g in G];w=[g[2]for g in G]
 W=[0];Y=[0];Q=[0]
 for i in range(nb):W.append(W[-1]+w[i]);Y.append(Y[-1]+w[i]*e[i]);Q.append(Q[-1]+w[i]*e[i]*e[i])
 def F(a,b):
  return(Q[b]-Q[a])-((Y[b]-Y[a])**2/(W[b]-W[a]))
 b1s=1e18;sp=0;lm=rm=0
 for h in range(2,nb-1):
  z=F(0,h)+F(h,nb)
  if z<b1s:b1s=z;sp=h;lm=Y[h]/W[h];rm=(Y[nb]-Y[h])/(W[nb]-W[h])
 d=abs(rm-lm);mu=M(y2);sg=1.4826*M([abs(z-mu)for z in y2])or .1
 se=sg*(1/W[sp]+1/(W[nb]-W[sp]))**.5
 if d<.13 or d/se<4:return('insufficient_data',None)if T else('no_change',None)
 tau=(u[sp-1]+u[sp])/2;P=[z for q,z in zip(t2,y2)if q>=tau];q=max(1,len(P)//3)
 if M(P[-q:])-M(P[:q])>.16:
  h=b0+max(.2,1.5*s0);E=None
  for i in range(n2-1,-1,-1):
   if sm[i]<=h:
    N2=sm[i+1:i+9]
    if len(N2)>=4 and min(N2)>h:E=(t2[i]+t2[i+1])/2 if i+1<n2 else t2[i];break
  N3=min(40,n2);H=[]
  for b in range(N3):
   c=b*n2//N3;d=(b+1)*n2//N3
   if d>c:H.append((M(t2[c:d]),M(y2[c:d])))
  u2=[x[0]for x in H];e2=[x[1]for x in H];bJ=(1e18,None)
  for s2 in range(3,len(u2)-3):
   J=(u2[s2-1]+u2[s2])/2
   X=[[1,min(z,J),max(0,z-J),sin(2*pi*z/30),cos(2*pi*z/30)]for z in u2]
   z2=O(X,e2)
   if z2<bJ[0]:bJ=(z2,J)
  J=bJ[1];o=(E+J)/2 if E is not None and J is not None else(J if J is not None else(E if E is not None else tau));lab='sustained_rise'
 else:
  lab='step_stable';i=next(i for i in range(n2)if t2[i]>=tau);o=(t2[i]+t2[i-1])/2 if i else t2[i]
 if T is not None:
  pn=sum(z>=o for z in t2)
  if o<T-7 and pn>=7 and t2[-1]-o>=14:return lab,o
  return'insufficient_data',None
 return lab,o
if __name__=='__main__':
 I=os.getenv('MAKEFUN_INPUT_DIR','/input');O2=os.getenv('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(O2,exist_ok=True)
 for f in os.listdir(I):
  if f.endswith('.in'):
   d=json.load(open(I+'/'+f));l,o=S(d['timestamps'],d['values']);open(O2+'/'+f[:-3]+'.out','w').write(json.dumps({'label':l,'onset_time':o}))
