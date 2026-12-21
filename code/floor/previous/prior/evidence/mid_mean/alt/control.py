from better import *
def inp():
    curves=Path('../../mid_bridge/cash.dat').read_text().splitlines()
    yield Path('pot.txt').read_text()
    for h in range(1811,2545):
        k=Q(h,50);j=k+Q(1,50)
        for i in [0,1]:
            r=price(k,i,True)[0]
            y=price(j,i,True)[1]
            rl=price(j,i)[0]
            yl=price(k,i)[1]
            yield f'{h} {i} {r} {y} {rl} {yl}\n'
            for e in [0,1]:
                zz=iter(map(int,curves[4*(h-1800)+2*i+e].split()))
                low=Line(list(zip(zz,zz)));low.lowercheck()
                x=[r*t+e*y for t in range(101)]
                g=[a-low.down(a) for a in x]
                yield ' '.join(map(str,g))+'\n'
if __name__=='__main__':
    Path('inp').write_text(''.join(inp()))
