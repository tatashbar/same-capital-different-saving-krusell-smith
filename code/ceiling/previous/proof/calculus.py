"""Rational audit of the interpolation constants. Run from this folder after prior/proof/shape.py."""
from fractions import Fraction as F
from pathlib import Path
from forecast import HCOEF
s=Path("check.cpp").read_text()
for row in HCOEF: assert ",".join(map(str,row)) in s
d=F(".001")
d2=F(".0017")
assert d+F(".054")*F(".0013")+F(".0005")<d2
assert F(".0000201")/F(".15")+d2*F(".15")/2+F(".001")*F(".37")<d
assert F(".00002")+F(".002")*F(".005")**2/8<F(".0000201")
assert F(".05")/F(".16")*F("1.002")<F(".32")
assert F("1.002")*(F(".0013")/F(".16")+2*(F(".05")/F(".16"))**2)<F(".22")
assert 2*F(".045")*F("1.004")*F(".32")+F(".15")*F(".048")<F(".037")
z=F(".99")
assert F(".45")*F(".0008")/z<F(".0004")
assert F(".37")/z<F(".38")
assert 2*F(".99")*F(".038911")<2*F(".03853")
assert F(".8")*F("1.02762")*6<5
assert (1+F(".160")+6*F(".006"))/z<F("1.21")
assert 1+1/F(".013")<78
assert F("1.054")/F(".11")<10
assert 1000*(2*F(".0013")/36+2*F(1,36**2))+6 < 8
# Bound the absolute second derivative of a product. Argument slope u,
# curvature v, amplitude x. For a spline at q include composition with q.
def term(b0,b1,b2,x,u,v,atq=False):
    return (b2+(F('.0013')*b1 if atq else 0))*x+2*b1*u+b0*v
def bundle(u,v,atq):
    return (term(6001,391,241,1,0,0,atq)
    +3*term(4001,901,1201,F('.5'),u,v,atq)
    +4001*(F(100,29)+F(100,14))*u*u
    +term(33,16,16,5,0,0,atq)+term(401,161,221,F('.55'),u,v,atq))
dk=2*bundle(d,d2,True)+720+500*(2*F('.046')*F('.22')+2*F('.09')*F('.32')**2+F('.15')*F('.0005'))
assert dk<5300
u=F('1.054')
ds=241+3*term(4001,901,1201,F('.5'),u,d)+4001*(F(100,29)+F(100,14))*u*u+term(33,16,16,5,80,0)+term(401,161,221,F('.55'),9,d)
assert ds<61000
print("Second derivative bounds rounded up, stock and saving", -(-dk//1),-(-ds//1))
assert F(".45")*(2*(F(".0008")/z)**2+F(".000037")/z)<F(".00002")
