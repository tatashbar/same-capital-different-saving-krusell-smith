"""Use python3 screen.py aB bB aG bG, with exact rational inputs."""
import sys
from fractions import Fraction as Q
def screen(aB,bB,aG,bG):
    b,g=1-bB,1-bG
    if not Q('.034')<=b<=Q('.036') or not Q('.037')<=g<=Q('.039'):
        return 'Outside this slope rectangle'
    z=aG/g
    p=b*z-aB
    print('Expansion fixed log stock',z,'Spread',p)
    if z>=Q('3.800'): return 'High expansion intercept'
    if z<=Q('3.74031') or g<=Q('.038') and z<=Q('3.74134') or g==Q('.037') and z<=Q('3.74269'):
        return 'Low expansion intercept'
    if aB/b<=Q('3.58906') or b>=Q('.035') and aB/b<=Q('3.59154') or b==Q('.036') and aB/b<=Q('3.59419'):
        return 'Low recession intercept'
    c=b+g*(1+3*b)/(1+3*g)
    if p>=Q('.0001')+c*(z-Q('3.67062')) or p<=-Q('.0001')+c*(z-Q('3.73056')):
        return 'Mean restriction'
    v=[(3740,4620,5610),(3750,4480,5670),(3760,4340,5740),(3770,4200,5800),
       (3780,4050,5860),(3800,3780,5980)]
    for (x,l,u),(y,m,w) in zip(v,v[1:]):
        if x<=1000*z<=y:
            t=(1000*z-x)/(y-x)
            if not l+t*(m-l)<10**6*p<u+t*(w-u):return 'Spread restriction'
    return ''
if __name__=='__main__':
    if len(sys.argv)!=5:sys.exit(__doc__)
    why=screen(*map(Q,sys.argv[1:]))
    if why.startswith('Outside'):print(why)
    elif why: print('Certified RMSE at least 50 ppm under the note assumptions.',why)
    else:print('Undecided. No claim of feasibility or accuracy.')
