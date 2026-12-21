from predict import *
import json
S=10**8
D=S*500**6
def exact(z):
    need(z.denominator==1)
    return str(z.numerator)
data=[]
for row in read():
    l,r,*delta=map(int,row)
    data.append([[exact(D*bounds(Q(l,50),i,row)[0]),exact(D*bounds(Q(r,50),i,row)[0]),delta[i]] for i in [0,1]])
p=Path(__file__).resolve().parent
(p.parent/'calculator.html').write_text((p/'calculator.template').read_text().replace('ROWS_JSON',json.dumps(data,separators=(',',':'))).replace('DENOMINATOR',str(D)))
