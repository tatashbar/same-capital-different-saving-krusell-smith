from trail import *

def bound(lev,low,H,goal):
    N=1200
    T=transfer(H,N)
    need(T.shape==(4,N+1) and np.all(T>=0) and np.all(T<=N) and np.all(T[:,1:]>=T[:,:-1]))
    D=cdf(T)
    need(np.all(D[:,-1]==Z) and np.all(D>=0) and np.all(D[:,1:]>=D[:,:-1]))
    weights=[[int(x)-int(y) for x,y in zip(v,[0]+list(v))] for v in D]
    for i in (0,1):
        a=goal-1
        need(Q('.9964')*alpha*output_bounds(a,i)[1]/a<Q('.03475'))
        best=Q(2)
        for k,l in zip(lev,low):
            if k<a or k>=H: continue
            t=k+Q('.1')
            y=price(k,i)[1]
            r=price(t,i)[0]
            residual=Q(0)
            for e in (0,1):
                v=2*i+e
                A=[100*l[v].down(x+e*y)-x for x in (j*r//100 for j in range(N+1))]
                for j in range(N-1,-1,-1):A[j]=min(A[j],A[j+1])
                residual+=mass[v]*Q(sum(u*z for u,z in zip(weights[v],A)),100*S*Z)
            jump=Q('.9964')*output_bounds(k,i)[1]-Q('.03475')*k-residual
            v=max(Q(0),goal-t)-jump
            if v<best: best=v;where=k
        print('Old, new, regime, least margin in millionths, cell',H,goal,i,rnd(best*10**6),where,flush=True)
        need(best>0)
if __name__=='__main__':
    lev,low,_=build()
    need(lev==[Q(j,10) for j in range(360,1201)])
    bound(lev,low,120,62)
    bound(lev,low,62,61)
    from excess import excess
    excess(lev,low,61,Q('53.2'),18,Q('37.25'),Q('.025'))
    excess(lev,low,Q('53.2'),Q('53'),18,Q('37.1'),Q('.024'))
