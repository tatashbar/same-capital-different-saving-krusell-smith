"""Usage: python3 screen.py aB bB aG bG  (decimal strings or fractions)."""
import sys
from fractions import Fraction as Q
def classify(aB,bB,aG,bG):
    b,g=1-bB,1-bG
    if not (Q('.034')<=b<=Q('.036') and Q('.037')<=g<=Q('.039')):
        return 'Outside slope rectangle'
    z=aG/g
    p=b*z-aB
    if z>=Q('3.76789'):return 'High expansion intercept'
    if z<=Q('3.74052') or g<=Q('.038') and z<=Q('3.74154') or g==Q('.037') and z<=Q('3.74289'):
        return 'Low expansion intercept'
    if aB<=b*Q('3.58929') or b>=Q('.035') and aB<=b*Q('3.59177') or b==Q('.036') and aB<=b*Q('3.59443'):
        return 'Low recession intercept'
    u=Q('.005525')+Q('.0065')*(z-Q('3.74'))+Q('.074')*(b-Q('.036'))-Q('.062')*(g-Q('.037'))
    l=Q('.004805')-Q('.0152')*(z-Q('3.74'))+Q('.04')*(b-Q('.034'))-Q('.062')*(g-Q('.039'))
    if not l<p<u:return 'Run length and spread'
    c=b+g*(1+3*b)/(1+3*g)
    if z>=Q('3.765') and z-(u+Q('.000026'))/c>=Q('3.689783'):
        return 'Slope-specific mean restriction'
    # Strict inequality for the conditional error term.
    low=max(Q('3.670900481'),Q('3.66360')+Q('.91')*(z-Q('3.74')),z-(u+Q('.000026'))/c)
    high=Q('3.689783') if z>=Q('3.765') else Q('3.73056')
    if p>=c*(z-low)+Q('.0001') or p<=c*(z-high)-Q('.0001'):
        return 'Mean and spread'
    return 'Undecided'
if __name__=='__main__':
    if len(sys.argv)!=5:sys.exit(__doc__)
    ab,bb,ag,bg=map(Q,sys.argv[1:])
    r=classify(ab,bb,ag,bg)
    if r=='Outside slope rectangle':print(r)
    else:
        z=ag/(1-bg)
        print('Expansion fixed log stock',z,'Spread',(1-bb)*z-ab)
        if r=='Undecided':print('Undecided. No feasibility or accuracy guarantee.')
        else:print('Certified RMSE at least 50 ppm under the report assumptions.',r)
