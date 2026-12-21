"""Optional floating-point witness discovery. Only proof/check.cpp verifies a witness."""
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from scipy.interpolate import BSpline
import time,sys
def dc(i,k):
  Y=[.99,1.01*(16/15)**.64][i]*k**.36
  co=np.array([[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]])/1.e12
  p=Y+.975*k-np.polyval(co[i,::-1],(k-45)/9)
  return p
def Y(k,j):return [.99,1.01*(16/15)**.64][j]*k**.36
def rho(k,j):return .99*(.975+.36*Y(k,j)/k)
def p(k,i):return dc(i,k)
def H(k,i):return .975*k+Y(k,i)-p(k,i)
def avg(k,j):return sum((7 if l==j else 1)/8*(H(k,l)-[[54826,18563],[63790,19292]][j][l]*1.e-9)/rho(k,l) for l in (0,1))

