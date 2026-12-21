"""Optional floating-point witness discovery. Only certify.cpp verifies a witness."""
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from scipy.interpolate import BSpline
import time,sys
def dc(i,k):
  Y=[.99,1.01*(16/15)**.64][i]*k**.36
  co=np.array([[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]])/1.e12
  p=Y+.975*k-np.polyval(co[i,::-1],(k-45)/9)
  return p
def Y(k,j):return [.99,1.01*(16/15)**.64][j]*k**.36
def rho(k,j):return .99*(.975+.36*Y(k,j)/k)
def p(k,i):return dc(i,k)
def H(k,i):return .975*k+Y(k,i)-p(k,i)
def avg(k,j):return sum((7 if l==j else 1)/8*(H(k,l)-[[54826,18563],[63790,19292]][j][l]*1.e-9)/rho(k,l) for l in (0,1))

import os
def search(name,df=2,slope=340):
  ti=time.time()
  a=np.loadtxt('../extension/inherited.txt').reshape(734,-1,2,4)
  b=np.loadtxt('../lower/improved.csv',skiprows=1,delimiter=',')[11:,2:]/1e6
  k0=a[:,0,0,0]/50;dr=a[:,:,:,3]/1.e10
  et=a[0,:,0,2]/1e3
  k=np.stack([k0[:704],k0[:704]+.02],axis=1).ravel()
  dr=np.repeat(dr[:704],2,axis=0)
  b=np.repeat(b[:704],2,axis=0)
  def spline(t):
    return BSpline.design_matrix(t,np.arange(36*df-3,51*df+4)/df,3).toarray()
  n=15*df+3
  L=n*(10 if name=='new' else 6)
  bds=[(-6000,6000)]*(2*n)+[(0,4000)]*(4*n)+([(0,5)]*(2*n)+[(0,25)]*(2*n) if name=='new' else [])+[(0,2000)]+[(-100,100)]*2
  for i in [0,n]:bds[i]=(0,0)
  def block(i,X,z=0):
    W=np.zeros((len(k),L+3)); W[:,(i+z)*n:(i+z+1)*n]=X;return W
  X=[]
  for j in range(2):
    for h in range(n-1):
      for f,mx in ([(2,slope),(4,slope),(0,380)]+([(6,2)] if name=='new' else [])):
        v=np.zeros(L+4);v[(f+j)*n+h]=1;v[(f+j)*n+h+1]=-1
        v[-1]=-mx/df;X.append(v.copy());v[:-1]*=-1;X.append(v)
        if h==0:continue
        v=np.zeros(L+4);v[(f+j)*n+h-1:(f+j)*n+h+2]=[1,-2,1]
        v[-1]=-{2:1100,0:150,4:1100,6:3}[f]/df**2;X.append(v.copy());v[:-1]*=-1;X.append(v)
  if name=='new':
    for i in range(2*n):
      for s in np.arange(.05,5.01,.1):
        v=np.zeros(L+4);v[6*n+i]=2*s;v[8*n+i]=-1;v[-1]=-s*s
        X.append(v)
  vec=[sp.csr_matrix(X)]
  obj=np.zeros(L+3);obj[-2:]=.5
  if name=="new":obj[8*n:10*n]=.00005
  def hs(z):return z-z*z/.6+np.maximum(0,z-.3)**2/.6
  qc=[(7/8,1/8),(1/8,7/8)]
  def row(I,i,t,u):
    K=k[I];S=spline(K)
    d=np.zeros((len(K),L+4));d[:,L+i+1]=-1
    C=0.
    def add(t,v): d[:,t*n:t*n+n]+=v
    add(i,-S)
    for j,x in enumerate([t,u]):
       w=qc[i][j];pj=p(K,j)
       q=pj+(K+b[I,j]-pj)*x
       R=spline(q);c=.975*K+Y(K,j)-q;C=C+w*c
       a=avg(q,j)-c;z=(q-pj)/rho(K,j)
       add(j,R*w)
       for y,z1,off in [(a,z,2),(hs(a),hs(z),4)]:
          add(j+off,w*R*y[:,None])
          add(i+off,-w*S*z1[:,None])
       if name=='new':
          r=1000*np.log(q/pj)
          add(j+6,-2*w*r[:,None]*S)
          add(j+8,w*S)
       else:r=1000*np.log(q/K)-[35,37][j]*np.log([36.61,42.46][j]/K)
       d[:,-1]+=w*r**2
    d[:,L]=np.min(dr[I,:,i]-et[None,:]*C[:,None],axis=1)
    return sp.csr_matrix(d)
  count=32;gf=np.arange(count+1)/count
  def scan(i,x):
    w=np.reshape(x[:L],(-1,n));S=spline(k)
    Z=[]
    for j in range(2):
      qq=[];cc=[];pj=p(k,j)
      for t in gf:
        q=pj+(k+b[:,j]-pj)*t
        c=.975*k+Y(k,j)-q;cc.append(c)
        D=avg(q,j)-c;d=(q-pj)/rho(k,j)
        R=spline(q)
        y=R@w[j]+D*(R@w[2+j])+hs(D)*(R@w[4+j])-d*(S@w[2+i])-hs(d)*(S@w[4+i])
        if name=='new':
            rr=1000*np.log(q/pj);y+=rr**2-2*rr*(S@w[6+j])+S@w[8+j]
        else:y+=(1000*np.log(q/k)-[35,37][j]*np.log([36.61,42.46][j]/k))**2
        qq.append(y)
      Z.append((np.array(qq).T*qc[i][j],np.array(cc).T*qc[i][j]))
    C=Z[0][1][:,:,None]+Z[1][1][:,None,:]
    upper=np.ones_like(C)*1e6
    for h,t in enumerate(et):upper=np.minimum(upper,dr[:,h,i,None,None]-t*C)
    v=((Z[0][0][:,:,None]+Z[1][0][:,None,:])+x[L]*upper-(S@w[i]+x[L+1+i])[:,None,None]).reshape((len(k),-1))
    m=v.argmax(axis=1)
    return v.max(axis=1),gf[m//len(gf)],gf[m%len(gf)]
  for i in range(2):
    for t,u in [(0,0),(1,0),(0,1),(1,1),(.5,.5)]:
      vec.append(row(np.arange(0,len(k),11),i,t,u))
  W=sp.vstack(vec,format='csr')
  best=1.e6
  for epoch in range(25):
    res=linprog(obj,W[:,:-1],-W[:,-1].toarray().ravel(),bounds=bds,method='highs-ipm',options={'time_limit':100})
    if not res.success:print(res.message);break
    dev=[]
    add=[]
    for i in range(2):
      val,u,v=scan(i,res.x)
      dev.append(val.max())
      I=np.arange(len(k)).reshape(-1,8)
      I=I[np.arange(len(I)),val[I].argmax(axis=1)]
      if epoch>=4:I=np.arange(len(k))
      I=I[val[I]>1e-5]
      if len(I):add.append(row(I,i,u[I],v[I]))
    if name=='new':
      X=[]
      for i,s in enumerate(res.x[6*n:8*n]):
        if s*s>res.x[8*n+i]+.0005:
          v=np.zeros(L+4);v[6*n+i]=2*s;v[8*n+i]=-1;v[-1]=-s*s;X.append(v)
      if X:add.append(sp.csr_matrix(X))
    score=res.fun+sum(dev)/2
    print(epoch, W.shape, res.fun, score, dev, time.time()-ti,flush=True)
    if score<best:
      best=score;X=res.x[:L].reshape(-1,n)[:8]
      with open(f'{name}{df}d.txt','w') as f:
        print(df,int(round(res.x[L]*1e7)),file=f)
        for r in X:print(*np.rint(r*1.e7).astype('int64'),file=f)
    if not len(add):break
    W=sp.vstack([W,*add],format='csr')
if __name__=='__main__':search(sys.argv[1],int(sys.argv[2]),float(sys.argv[3]))
