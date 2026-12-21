from conditioned import *
lev,moves,_=determine('improved.csv',H=Q('50.3'),steps=160,D=200)
dist=conditional(lev,moves,T=140)
np.save('dist.npy',dist)
