from source import *
def solve(label='a',df=1,step=4,gain=True,loss=True,fit=False,epochs=20,drift='../final/upper.txt',shift=0.):
 t0=time.time()
 nodes=np.arange(0,1408,step)
 h=nodes//2
 k=(1811+h)/50+(nodes%2*.02 if step==1 else .01)
 N=len(k);mul=np.array([[7,1],[1,7]])/8
 b=np.loadtxt('../prior/lower/improved.csv',skiprows=1,delimiter=',')[11:715,2:][h]/1e6
 def spline(k):return BSpline.design_matrix(k,np.arange(36*df-3,51*df+4)/df,3).toarray()
 m=15*df+3
 dr=np.loadtxt(drift).reshape(704,-1,2,7)[h]
 gam=np.zeros((N,2))
 et=dr[0,:,0,2]/1000
 dr=dr[:,:,:,3:]/1.e10-shift
 credit=np.loadtxt('../credit/tilt.csv',skiprows=1,delimiter=',').reshape(704,2,4)[h,:,2:]/1e8
 lt=None
 if loss:lt=np.loadtxt('../losses/gain_loss.txt').reshape(704,2,2,-1,6)[h]
 baseLoss=np.array([[54826,18563],[63790,19292]])*1.e-9
 M=14
 L=M*m
 bounds=[]
 sizes=[(-6000,6000,390,240),(0,4000,900,1200),(0,4000,900,1200),(-32,32,15,15),(0,400,160,220),(0,3000,800,1200),(0,6,3,5)]
 init=[]
 for n,(lo,hi,g,p2) in enumerate(sizes):
    if (not gain and n in (3,4)) or (fit and n==6):lo=hi=0
    for j in range(2):
      for i in range(m):
        t=len(bounds)
        bounds.append((lo,hi) if not (n==0 and i==0) else (0,0))
        if lo==hi:continue
        if i:
          v=np.zeros(L+4);v[t]=1;v[t-1]=-1;v[-1]=-g/df;init.append(v.copy());v[:-1]*=-1;init.append(v.copy())
        if i>=2:
          v=np.zeros(L+4);v[t]=1;v[t-1]=-2;v[t-2]=1;v[-1]=-p2/df**2;init.append(v.copy());v[:-1]*=-1;init.append(v.copy())
 bounds+=[(0,2000),(-100,100),(-100,100)]
 obj=np.zeros(L+3);obj[-2:]=.5;obj[2*m:6*m]=.000000025;obj[8*m:12*m]=.000000025
 def a2(x,r):return r*.5-np.maximum(0,r-x)**2/(2*r)
 def feats(x,y):return [np.ones_like(x),x,a2(x,.29),y,np.minimum(x,.11*y),a2(x,.14)]
 A=.99*1.038; a=b1=0; pre=[]
 for n in range(1,14):
    a=.8*A*(1+a); b1=.8*(.03853*(1+pre[-1][0] if pre else 1)+b1)
    pre.append((a,b1))
 def branch(j,i,I,t,u):
    K=k[I];pj=p(K,j)
    width=K+b[I,j]-pj
    B,g=credit[I,j,:].T
    lim=np.minimum(width,B/(1+g))
    for aa,bb in pre:lim=np.minimum(lim,(B+g*bb)/(1+g*(1+aa)))
    d=t*lim
    q=pj+d;C=H(K,j)-d
    D=avg(q,j)-C
    x=d/rho(K,j)
    if lt is not None:
      lb=d*0
      for aa,bb in pre:lb=np.maximum(lb,d*aa-bb)
      z=lt[I,i,j]
      x=x+np.maximum(0,np.max((z[:,:,4]+z[:,:,5]*(d+lb)[:,None])*1.e-10+z[:,:,3]*.001*d[:,None],axis=1)-baseLoss[i,j])/rho(K,j)
    y=np.minimum([4.33982,4.15778][j],np.maximum(0,(B-d)/g-d))
    lb=d*0
    for aa,bb in pre:lb=np.maximum(lb,d*aa-bb)
    y=np.where(u==0,lb,np.where(u==1,y,np.minimum(y,np.maximum(lb,D/.11))))
    Z=(.96 if j==i else .80)*(y+d) if gain else y*0
    err=1000*np.log(q/pj) if not fit else 1000*np.log(q/K)-[35,37][j]*np.log([36.61,42.46][j]/K)
    return q,err,d/width,C,feats(D,y),feats(x,Z),d
 def interpolate(I,i,t,u,C):
    return np.min(dr[I,:,i,0]*(1-t[:,None])*(1-u[:,None])+dr[I,:,i,1]*(1-t[:,None])*u[:,None]+dr[I,:,i,2]*t[:,None]*(1-u[:,None])+dr[I,:,i,3]*t[:,None]*u[:,None]-et*C[:,None],axis=1)
 S=spline(k)
 def row(I,i,t,u,zt,zu,sol):
    A=np.zeros((len(I),L+4));A[:,L+1+i]=-1
    def add(j,W):A[:,j*m:j*m+m]+=W
    T=[];c=0.; p1=0;p2=0
    for j,(s,z) in enumerate(((t,zt),(u,zu))):
       w=mul[i,j]
       q,r,a,C,v,V,d=branch(j,i,I,s,z)
       if j==i:pen=.875*gam[I,i]*V[3]/.96
       T.append(a);c+=w*C;p1+=w*V[1];p2+=w*V[3]
       Q=spline(q);R=S[I]
       for off,(vx,Vx) in enumerate(zip(v,V)):
          add(2*off+j,w*vx[:,None]*Q)

       if not fit:
          g0=R@sol[12+j]
          add(12+j,w*2*(g0-r)[:,None]*R)
          A[:,-1]+=w*(r*r-g0*g0)
       else:A[:,-1]+=w*r*r
    for of,vx in enumerate(feats(p1,p2)):add(2*of+i,-vx[:,None]*R)
    A[:,L]=interpolate(I,i,*T,c)-pen
    return sp.csr_matrix(A)
 old={}
 def scan(i,X,count):
    sol=X[:L].reshape(M,m)
    val=[];den=[];cc=[];zz=[];XX=[];YY=[]
    I=np.arange(N);g0=S@sol.T
    gf=np.linspace(0,1,count+1)
    for j in (0,1):
      ar=[];ts=[];cs=[];zbest=[];xx=[];yy=[]
      K=k;pj=p(K,j);B,g=credit[:,j,:].T
      lim=np.minimum(K+b[:,j]-pj,B/(1+g))
      for aa,bb in pre:lim=np.minimum(lim,(B+g*bb)/(1+g*(1+aa)))
      knee=(B-g*[4.33982,4.15778][j])/(1+g)
      d=lim
      for _ in range(7): d=(B-g*(avg(pj+d,j)-H(K,j)+d)/.11)/(1+g)
      gf1=np.vstack([np.broadcast_to(gf[:,None],(len(gf),N)),np.maximum(0,np.minimum(1,knee/lim)),np.maximum(0,np.minimum(1,d/lim))])
      if epoch>=12 and i in old:
         plus=old[i][j][None,:]+np.array([0.,-.002,-.005,-.01,-.016,-.026,.002,.005,.01,.016,.026])[:,None]
         gf1=np.vstack([gf1,np.clip(plus,0,1)])
      if j==0:gf0=gf1
      for t in gf1:
        y=[];yx=[]
        for z in range(3 if gain else 1):
          q,r,a,C,v,V,d=branch(j,i,I,t,z)
          Q=spline(q)
          b0=(r-g0[:,12+j])**2
          for l in range(6):
            b0+=v[l]*(Q@sol[2*l+j])
          if j==i:b0-=X[L]*gam[I,i]*V[3]/.96
          y.append(b0);yx.append(V[3]*mul[i,j])
        ar.append(np.array(y)*mul[i,j]);xx.append(V[1]*mul[i,j]);yy.append(yx);ts.append(a);cs.append(C*mul[i,j])
      XX.append(np.array(xx).T);YY.append(np.array(yy).transpose(2,0,1));val.append(np.array(ar).transpose(2,0,1));den.append(np.array(ts).T);cc.append(np.array(cs).T)
    t=den[0][:,:,None];u=den[1][:,None,:]
    C=cc[0][:,:,None]+cc[1][:,None,:]
    r0=np.ones_like(C)*1000
    for hh,e in enumerate(et):
      v=dr[:,hh,i,:,None,None]
      f=v[:,0]*(1-t)*(1-u)+v[:,1]*(1-t)*u+v[:,2]*t*(1-u)+v[:,3]*t*u
      r0=np.minimum(r0,f-e*C)
    xm=XX[0][:,:,None]+XX[1][:,None,:]
    cost=X[L]*r0-X[L+1+i]
    for l in (0,1,2,5):cost-=feats(xm,0)[l]*g0[:,2*l+i,None,None]
    best=np.full((N,),-1e6); ret=np.zeros((4,N))
    for l1 in range(3 if gain else 1):
       for l2 in range(3 if gain else 1):
          ym=YY[0][:,:,None,l1]+YY[1][:,None,:,l2]
          v=cost+val[0][:,:,None,l1]+val[1][:,None,:,l2]-g0[:,6+i,None,None]*ym-g0[:,8+i,None,None]*np.minimum(xm,.11*ym)
          v=v.reshape((N,-1))
          n=v.argmax(axis=1);a=n//len(gf1);barg=n%len(gf1);valn=v[I,n]
          mask=valn>best;best[mask]=valn[mask];ret[:,mask]=np.stack((gf0[a[mask],I[mask]],gf1[barg[mask],I[mask]],a[mask]*0.+l1,barg[mask]*0.+l2))
    old[i]=ret.copy()
    return (best,*ret)
 z=np.zeros((M,m));z[12:]=1
 if not fit:
    z[12:]=np.loadtxt('seed'+str(df)+'.txt',skiprows=13)/1e7
    for j in range(2):
       for jj,yy in enumerate(z[12+j]):bounds[(12+j)*m+jj]=(yy,yy)
 vec=[sp.csr_matrix(init)]
 for i in (0,1):
    for a,b0 in [(0,0),(1,1),(0,1),(1,0),(.45,.45)]:
       for t in range(3 if gain else 1):
          vec.append(row(np.arange(0,N,max(1,N//44)),i,a,b0,t,t,z))
 W=sp.vstack(vec,format='csr');best=1.e6
 obj+=np.asarray(W[len(init):,:-1].mean(axis=0)).ravel()*2e-5
 for epoch in range(epochs):
    res=linprog(obj,W[:,:-1],-W[:,-1].toarray().ravel(),bounds=bounds,method='highs-ipm',options={'time_limit':300})
    if not res.success:print(res.message,flush=True); break
    sx=res.x[:L].reshape(M,m)
    if epoch in (8,16):
       W=W[np.logical_or(np.arange(W.shape[0])<len(init),res.slack<1.5)]
    v=[];ub=[]
    for i in [0,1]:
       dev,a,bb,r,t=scan(i,res.x,18 if epoch<10 else 36)
       ub.append(dev.max())
       I=np.arange(N)
       I=I[dev>1e-5]
       if len(I)>165:
          blocks=np.array_split(np.arange(N),159)
          I=np.array([l[np.argmax(dev[l])] for l in blocks])
          I=I[dev[I]>1e-5]
       if len(I):v.append(row(I,i,a[I],bb[I],r[I],t[I],sx))
    score=sum(res.x[-2:])*.5+sum(ub)/2
    print(label,epoch,W.shape,round(res.fun,7),round(score,7),np.round(ub,5),round(res.x[L],3),round(time.time()-t0,2),flush=True)
    if score<best:
       best=score
       with open(label+'.txt','w')as f:
          print(df,round(res.x[L]*1e7),file=f)
          for r in sx:print(*np.rint(r*1.e7).astype('int64'),file=f)
    if not len(v):break
    W=sp.vstack([W,*v],format='csr')
if __name__=='__main__':solve(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),bool(int(sys.argv[4])),fit=bool(int(sys.argv[5])) if len(sys.argv)>5 else False)
