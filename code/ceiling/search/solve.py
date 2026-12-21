from source import *
import ctypes as ct
separate=ct.CDLL('./test.so').sep
separate.argtypes=[ct.c_int]*4+[ct.c_double]*3+[ct.c_void_p]*7
separate.restype=None
def solve(label='a6',epochs=21):
 df=2;step=1;gain=True;loss=True;fit=False;free=False
 drift='../mesh/upper.txt';jq='../fine/upper.txt'
 radius=.05;price=6;late=45;alpha=.11
 t0=time.time()
 nodes=np.arange(0,1408,step)
 h=nodes//2
 k=(1811+h)/50+(nodes%2*.02 if step==1 else .01)
 N=len(k);mul=np.array([[7,1],[1,7]])/8
 b=np.loadtxt('../previous/prior/lower/improved.csv',skiprows=1,delimiter=',')[11:715,2:][h]/1e6
 def spline(k):return BSpline.design_matrix(k,np.arange(36*df-3,51*df+4)/df,3).toarray()
 m=15*df+3
 dr=np.loadtxt(drift).reshape(704,-1,2,28)[h]
 gam=np.zeros((N,2))
 et=dr[0,:,0,2]/1000
 dr=dr[:,:,:,3:].reshape(N,-1,2,5,5)/1.e10
 credit=np.loadtxt('../previous/credit/tilt.csv',skiprows=1,delimiter=',').reshape(704,2,4)[h,:,2:]/1e8
 lt=None
 if loss:lt=np.loadtxt('../previous/losses/gain_loss.txt').reshape(704,2,2,-1,6)[h]
 joint=np.loadtxt(jq).reshape(-1,6,8,2,8)
 jm=joint[0,:,0,0,2]*.001
 jj=np.full((704,6,8,2,4),10.)
 jj[:len(joint)]=joint[:,:,:,:,4:]*1.e-10
 jj=jj[h]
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
 def feats(x,y):return [np.ones_like(x),x,a2(x,.29),y,np.minimum(x,alpha*y),a2(x,radius)]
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
    y=np.where(u==0,lb,np.where(u==1,y,np.minimum(y,np.maximum(lb,D/alpha))))
    Z=(.96 if j==i else .80)*(y+d) if gain else y*0
    err=1000*np.log(q/pj) if not fit else 1000*np.log(q/K)-[35,37][j]*np.log([36.61,42.46][j]/K)
    return q,err,d/width,C,feats(D,y),feats(x,Z),d
 band=b
 def interp(I,i,t,u,C,xm):
    x=np.minimum(3,(t*4).astype(int));y=np.minimum(3,(u*4).astype(int))
    a=(t*4-x);b=(u*4-y)
    out=C*0+1000
    for hh,e in enumerate(et):
       d=dr[:,hh,i]
       rc=(d[I,x,y]*(1-a)+d[I,x+1,y]*a)*(1-b)+(d[I,x,y+1]*(1-a)+d[I,x+1,y+1]*a)*b-e*C
       out=np.minimum(out,rc)
    width=k[:,None]+band-np.stack([p(k,j) for j in [0,1]],axis=1)
    d0=width[I,0]*t;d1=width[I,1]*u
    x0=d0*mul[i,0]+d1*mul[i,1]+.003
    lam=np.clip(np.floor(price+0*x0),1,8).astype(int)
    jv=out+1
    for n,e in enumerate(jm):
       d=jj[:,n,:,i,:]
       c0=(d[I,lam-1,0]*(1-t)+d[I,lam-1,2]*t)*(1-u)+(d[I,lam-1,1]*(1-t)+d[I,lam-1,3]*t)*u-e*C
       jv=np.minimum(jv,c0)
    ev=xm-d0*mul[i,0]/rho(k[I],0)-d1*mul[i,1]/rho(k[I],1)
    surplus=np.maximum(0,out-jv-lam*ev)
    return out,surplus,surplus/lam
 S=spline(k)
 info=[np.zeros((len(init),9))]
 def row(I,i,t,u,zt,zu,sol,opt=0):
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
    out,b1,x1=interp(I,i,*T,c,p1)
    d0=branch(0,i,I,t,zt)[-1];d1=branch(1,i,I,u,zu)[-1]
    z0=np.clip(np.maximum(.015+.996*d0-1.21*d1,-.017+.996*d1-1.21*d0),0,.035)
    p1+=.982*x1*opt+.032*z0*z0
    for of,vx in enumerate(feats(p1,p2)):add(2*of+i,-vx[:,None]*R)
    A[:,L]=out-b1*(1-opt)-pen
    a0=branch(0,i,I,t,zt);a1=branch(1,i,I,u,zu)
    info.append(np.column_stack((k[I],np.full(len(I),i),a0[-1],a1[-1],a0[4][3],a1[4][3],p1,p2,A[:,L])))
    return sp.csr_matrix(A)
 old={}
 cache={}
 def scan(i,X,count):
    sol=X[:L].reshape(M,m)
    I=np.arange(N);g0=S@sol.T
    gf=np.linspace(0,1,count+1)
    data=[]
    for j in (0,1):
      K=k;pj=p(K,j);B,g=credit[:,j,:].T
      lim=np.minimum(K+b[:,j]-pj,B/(1+g))
      for aa,bb in pre:lim=np.minimum(lim,(B+g*bb)/(1+g*(1+aa)))
      knee=(B-g*[4.33982,4.15778][j])/(1+g)
      d=lim
      for _ in range(7): d=(B-g*(avg(pj+d,j)-H(K,j)+d)/alpha)/(1+g)
      gf1=np.vstack([np.broadcast_to(gf[:,None],(len(gf),N)),np.maximum(0,np.minimum(1,knee/lim)),np.maximum(0,np.minimum(1,d/lim))])
      if epoch>=9 and i in old:
         plus=old[i][j][None,:]+np.array([0.,-.0005,-.002,-.005,-.01,-.016,-.026,.0005,.002,.005,.01,.016,.026])[:,None]
         gf1=np.vstack([gf1,np.clip(plus,0,1)])
      T=len(gf1)
      valid=(i,j,count) in cache and epoch<9
      if valid: tmp=cache[(i,j,count)]
      else:
        tmp=[]
        ids=np.tile(I,T)
        for z in range(3):
           q,r,a,C,v,V,d=branch(j,i,ids,gf1.ravel(),z)
           if not z: Q=sp.csr_matrix(BSpline.design_matrix(q,np.arange(36*df-3,51*df+4)/df,3))
           tmp.append((q,r,a,C,v,V,d,Q))
        if epoch<9:cache[(i,j,count)]=tmp
      vals=[];zz=[]
      for z in range(3):
        q,r,a,C,v,V,d,Q=tmp[z]
        if not z:
           coeff=Q@sol[j:12:2].T
           base=(r-np.tile(g0[:,12+j],T))**2
           for l in (0,1,2,5):base+=v[l]*coeff[:,l]
        vals.append((base+v[3]*coeff[:,3]+v[4]*coeff[:,4]).reshape(T,N));zz.append(V[3].reshape(T,N))
      ret=np.empty((N,T,10))
      for h1,vv in enumerate([a,C,V[1],V[1]-d/np.tile(rho(k,j),T)]):ret[:,:,h1]=mul[i,j]*vv.reshape(T,N).T if h1 else vv.reshape(T,N).T
      for md in (0,1):
        e=np.array(vals)-np.array(zz)*(g0[:,6+i]+md*alpha*g0[:,8+i])
        ret[:,:,4+md]=e.max(axis=0).T*mul[i,j];ret[:,:,6+md]=e.argmax(axis=0).T
      ret[:,:,8]=gf1.T;ret[:,:,9]=d.reshape(T,N).T;data.append(ret)
    res=np.zeros((N,6))
    args=[np.ascontiguousarray(q,dtype='d') for q in [np.array(data),et,dr,jm,jj,g0,res]]
    separate(N,T,i,price,X[L],radius,X[L+1+i],*[q.ctypes.data for q in args])
    old[i]=res[:,1:3].T.copy()
    return tuple(res.T)
 z=np.zeros((M,m));z[12:]=1
 if not fit:
    z[12:]=np.loadtxt('seed.txt')/1e7
    for j in range(2):
       if not free:
        for jn,yy in enumerate(z[12+j]):bounds[(12+j)*m+jn]=(yy,yy)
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
    if epoch>=6:
       mass=-res.ineqlin.marginals
       np.savetxt(label+'.mass',np.column_stack((np.vstack(info),mass))[mass>1e-7],fmt='%.9f')
    if epoch in (6,12,18,24,30):
       info=[np.vstack(info)[np.logical_or(np.arange(W.shape[0])<len(init),res.slack<.2)]]
       W=W[np.logical_or(np.arange(W.shape[0])<len(init),res.slack<.2)]
    v=[];ub=[]
    for i in [0,1]:
       dev,a,bb,r,t,o=scan(i,res.x,16 if epoch<7 else late)
       ub.append(dev.max())
       I=np.arange(N)
       I=I[dev>1e-5]
       if len(I)>230:
          blocks=np.array_split(np.arange(N),228)
          I=np.array([l[np.argmax(dev[l])] for l in blocks])
          I=I[dev[I]>1e-5]
       if len(I):v.append(row(I,i,a[I],bb[I],r[I],t[I],sx,o[I]))
    score=sum(res.x[-2:])*.5+sum(ub)/2
    print(label,epoch,W.shape,round(res.fun,7),round(score,7),np.round(ub,5),round(res.x[L],3),round(time.time()-t0,2),flush=True)
    if score<best:
       best=score
       with open(label+'.txt','w')as f:
          print(df,round(res.x[L]*1e7),file=f)
          for r in sx:print(*np.rint(r*1.e7).astype('int64'),file=f)
    if not len(v):break
    W=sp.vstack([W,*v],format='csr')
if __name__=='__main__':solve()
