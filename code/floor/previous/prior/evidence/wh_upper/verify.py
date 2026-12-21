from gen import *
def check():
    ls,inp=data()
    n=inp[1]
    for i,k in enumerate(ls):
        a=max(Q('36.23'),k/Q('1.05'))
        for j in range(2):
            q=ls[inp[3+n+6*i+j]]
            need(q<=Q('1.05')*pp(a,j))
    raw=cash()
    with TemporaryDirectory(dir='.') as w:
        def compile(path,out):
            run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',path,'-o',w+'/'+out],check=True)
        compile('verify.cpp','verify')
        base=Path('../ix_moments/cash.dat').read_text()
        need(len(base.splitlines())==851*4)
        def prefix(line):
            n=len(line.split())
            need(n%2==0)
            return str(n//2)+' '+line
        buf=[str(len(ls)),*map(prefix,base.splitlines())]
        lines=list(map(prefix,raw.splitlines()))
        need(len(lines)==4*len(ls))
        for i in range(len(ls)):
            buf.append(' '.join(map(str,inp[3+n+6*i:9+n+6*i])))
            buf.extend(lines[4*i:4*i+4])
        audit=run([w+'/verify'],input='\n'.join(buf)+'\n',text=True,check=True,stdout=-1).stdout
        shift=int(audit.split('shift ')[1].split()[0])
        need(shift<=(300000 if tag=='775' else 0))
        print(audit,end='')
    Path('cash'+tag+'.dat').write_text(''.join(l+'\n' for j,l in enumerate(raw.splitlines()) if j%16<4))
def norm_checks():
    r=Q('.00005')
    bias=Q(3,10**10)
    M=Q('.00415')
    need(Q('.991')*M**2+(r/Q('.034'))**2/14 < (M-bias)**2)
    for g,m in [('.0001','.00283'),('.0002','.00187'),('.00034','.00136')]:
        g,m=Q(g),Q(m)
        # (M-bias)^(5/4) >= .993 M^(5/4) + .1 ||d||^(5/4)
        # use Bernoulli and raise both sides to power 4
        need((Q('.007')-Q(5,4)*bias/m)**4*m**5 > Q('.0625')**4*(Q(5,3)*g/Q('.034'))**5*(Q(9,64)*(r/g)**2)**4)
    print('Norm checks passed for',Z,flush=True)
if __name__=='__main__':
    norm_checks()
    check()
