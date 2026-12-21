from gen import *
def check(cached=False):
    ls,inp=data()
    raw=Path(name).read_text() if cached else cash()
    with TemporaryDirectory(dir='.') as w:
        def compile(path,out):
            run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',path,'-o',w+'/'+out],check=True)
        compile('../ks_path/forecast/floor.cpp','floor')
        compile('verify.cpp','verify')
        n=inp[1]
        base=[1,n,1250,*inp[3:3+n],0,0,*inp[5+n:9+n]]
        base=run([w+'/floor'],input=' '.join(map(str,base))+'\n',text=True,stdout=-1,check=True).stdout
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
        run([w+'/verify'],input='\n'.join(buf)+'\n',text=True,check=True)
def norm_checks():
    r=Q('.00005')
    bias=Q(3,10**10)
    M=Q('.00950')
    need(Q('.992')*M**2+(r/Q('.034'))**2/3 < (M-bias)**2)
    for g,m in [('.0001','.00283'),('.0002','.00187'),('.00034','.00136')]:
        g,m=Q(g),Q(m)
        # (M-bias)^(5/4) >= .993 M^(5/4) + .1 ||d||^(5/4)
        # use Bernoulli and raise both sides to power 4
        need((Q('.007')-Q(5,4)*bias/m)**4*m**5 > Q('.1')**4*(Q(5,3)*g/Q('.034'))**5*(Q(9,64)*(r/g)**2)**4)
    print('Norm checks passed for',Z)
if __name__=='__main__':
    norm_checks()
    check('--cached' in sys.argv)
