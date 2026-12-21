from screen import classify,Q
def result(z,p,b,g):
    z,p,b,g=map(Q,[z,p,b,g])
    return classify(b*z-p,1-b,g*z,1-g)
def need(t):
    if not t:raise ArithmeticError
need(result('3.762','.005080','.035','.038')=='Undecided')
need(result('3.74052','.005080','.036','.039')=='Low expansion intercept')
need(result('3.76789','.005080','.034','.037')=='High expansion intercept')
need(result('3.765','.005080','.036','.039')=='Slope-specific mean restriction')
need(result('3.76666','.005080','.035','.038')=='Slope-specific mean restriction')
need(result('3.762','.0045726','.035','.038')=='Run length and spread')
need(result('3.762','.005532','.035','.038')=='Run length and spread')
need(result('3.762','.005080','.036001','.038')=='Outside slope rectangle')
need(result('3.74154','.005080','.034','.038')=='Low expansion intercept')
need(result('3.74289','.005080','.035','.037')=='Low expansion intercept')
need(result('3.762','.0071','.035','.037')=='Low recession intercept')
need(result('3.7416','.00524','.035','.038')=='Mean and spread')
print('All twelve screen tests passed.')
