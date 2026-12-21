from trail import *
def excess(lev,low,H,goal,A0,L0,w):
    N=1200
    T=transfer(H,N)
    need(T.shape==(4,N+1) and np.all(T>=0) and np.all(T<=N) and np.all(T[:,1:]>=T[:,:-1]))
    D=cdf(T)
    need(np.all(D[:,-1]==Z) and np.all(D>=0) and np.all(D[:,1:]>=D[:,:-1]))
    weights=[[int(x)-int(y) for x,y in zip(v,[0]+list(v))] for v in D]
    need(A0>=12 and (w*S).denominator==1)
    mu=[]
    for i in (0,1):
        mu.append([sum(mass[v]*sum(Q(min(n,100*B)*x,Z*100) for n,x in enumerate(weights[v])) for v in (2*i,2*i+1)) for B in range(13)])
    print('truncation floors',*[rnd(row[-1]*10**6) for row in mu])
    for i in (0,1):
        best=0
        contraction=0
        for k,l in zip(lev,low):
            if k<Q('41.3') or k>=H: continue
            t=k+Q('.1')
            r=price(k,i,True)[0]
            y=price(t,i,True)[1]
            rho=beta*xx(r)
            need(0<rho<1)
            contraction=max(contraction,rho)
            def s(a):return xx(max(x-l[2*i+e].down(x) for e in range(2) for x in [r*a+y*e]))
            need(s(12)<=A0)
            u=max(Q(0),s(A0)-A0)
            p=[]
            for B in range(13):
                c=u/(A0-B)
                need(0<=c<=rho)
                p.append((t-mu[i][B])*c/(1-rho+c))
            if min(p)>best:best=min(p);where=k
        print('Contraction bound',i,'below threshold',rnd((Q('41.3')+Q('.89')-mu[i][-1])*10**6,True),'high',rnd(best*10**6,True),'at',where if best else 'all','max contraction',rnd(contraction*10**9,True))
        need(Q('41.3')+Q('.89')-mu[i][-1]<=L0 and best<=L0)
    for i in (0,1):
        a=goal-1
        need(Q('.9964')*alpha*output_bounds(a,i)[1]/a<Q('.03475'))
        best=Q(2)
        for k,l in zip(lev,low):
            if k<a or k>=H: continue
            t=k+Q('.1')
            y=price(k,i)[1]
            r=price(t,i)[0]
            residual=w*(k-L0)
            for e in (0,1):
                v=2*i+e
                def proj(j):
                    x=j*r//100
                    return 100*l[v].down(x+e*y)-x-j*int(w*S)
                cap=proj(A0*100)
                A=[min(proj(j),cap) for j in range(N+1)]
                for j in range(N-1,-1,-1):A[j]=min(A[j],A[j+1])
                residual+=mass[v]*Q(sum(u*z for u,z in zip(weights[v],A)),100*S*Z)
            jump=Q('.9964')*output_bounds(k,i)[1]-Q('.03475')*k-residual
            v=max(Q(0),goal-t)-jump
            if v<best: best=v;where=k
        print('Old, new, regime, margin in millionths, cell',H,goal,i,rnd(best*10**6),where,flush=True)
        need(best>0)
