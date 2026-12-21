from combine import *
def lookup2(m,x):
 t=m[:,0];cl=np.minimum(x,t[-1]-1)
 v=lookup(m,cl);tail=(x>=t[-1]);v[tail]=m[-1,1:]
 v[tail,0]+=(x[tail]-t[-1])//100
 return v
def bounds():
 c=table();n=np.arange(101)
 tail=rnd(Q('.94')**120*S,True)
 with open('cashbound.txt','w')as f:
  for h in range(1811,2515):
    l=Q(h,50);u=Q(h+1,50)
    k=(h-1800)//5;t=Q(k+360,10);assert t<=l<=u<=t+Q('.1')
    w=rnd((l**8-t**8)/((t+Q('.1'))**8-t**8)*S)
    for j in (0,1):
      r=price(l,j,True)[0];y=price(u,j,True)[1]
      for e in (0,1):
        v=2*j+e;x=r*n+e*y
        left=lookup2(c[4*k+v],x)
        right=lookup2(c[4*k+v+4],x)
        lev=((S-w)*left+w*right)//S
        assert abs(lev).max()<6*S
        a=x-lev[:,0]+(lev[:,1]*tail+S-1)//S
        b=lev[:,1]*10//61
        print(h,j,e,*a,*b,file=f)
if __name__=='__main__':bounds()
