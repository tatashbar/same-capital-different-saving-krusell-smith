"""Verify an optional bound on continuation values using tilt.csv."""
import csv
import sys
V = 4643, 4397
T = 433982, 415778
with open(sys.argv[1]) as f:
    rows = csv.reader(f)
    assert next(rows) == ['h', 'j', 'B', 'gamma']
    minima = [10**20] * 2
    for h in range(1811,2515):
        for j in (0,1):
            a, b, B, r = map(int,next(rows))
            assert a==h and b==j and r>0
            assert T[j] == 84*V[j]+10*V[1-j]
            margin = (100000000+r)*V[j]*100 - B*100000 - 100000000*T[j]
            minima[j]=min(minima[j],margin)
    assert next(rows,None) is None
    assert minima==[590319500,215324300] and min(minima)>0
    print("Minimum continuation margins in 1e-13", *minima)
