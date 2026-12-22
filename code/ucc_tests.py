"""Reproduction tests. Run: python ucc_tests.py  (needs numpy, scipy)"""
import math, random
import numpy as np
from scipy.optimize import linprog
import ucc_engine as A, ucc_curvature as B, ucc_general as G
from ucc_distance import distance_bounds

def sines(rng): return [(rng.uniform(-2,2), rng.uniform(.5,12), rng.uniform(0,6)) for _ in range(3)]
def exact(ps): return sum(a*(math.cos(p)-math.cos(k+p))/k for a,k,p in ps)
def fn(m, ps):
    def f(x):
        s = 0
        for a,k,p in ps: s = s + a*m.sin(k*x+p)
        return s
    return f

def adaptive(m, name, count=200):
    rng = random.Random(1); bad = 0
    for _ in range(count):
        ps = sines(rng)
        v,b,_,ok = m.integrate(fn(m,ps), 0, 1, 10**rng.uniform(-7,-2))
        bad += not ok or abs(v-exact(ps)) > b+1e-12
    print(f"{name}: {bad} violations in {count} cases"); return bad

def general(count=200):
    rng = random.Random(2); bad = 0
    for _ in range(count):
        ps = sines(rng); n = rng.randint(1,4); N = rng.randint(n,14)
        x = np.sort(np.r_[0,1,[(i+rng.uniform(-.3,.3))/N for i in range(1,N)]])
        lo = np.zeros(N); hi = np.zeros(N)
        for a,k,p in ps:
            for i in range(N):
                s = A.isin((k*x[i]+p+n*math.pi/2, k*x[i+1]+p+n*math.pi/2))
                e = sorted([a*k**n*s[0], a*k**n*s[1]]); lo[i]+=e[0]; hi[i]+=e[1]
        y = [sum(a*math.sin(k*t+p) for a,k,p in ps) for t in x]
        try:
            l,u = G.enclosure(x,y,n,lo,hi,grid=30)
            bad += not l-1e-10 <= exact(ps) <= u+1e-10
        except ValueError: bad += 1
    print(f"global order-n enclosure: {bad} violations in {count} cases"); return bad

def contradiction():
    try: G.enclosure([0,.25,.5,.75,1],[0,0,1,0,0],2,[-.1]*4,[.1]*4)
    except ValueError: print("contradictory data rejected: OK"); return 0
    print("contradictory data rejected: FAILED"); return 1

def distance():
    rng = random.Random(0); worst = 0
    g, dt = 601, .01; idx = range(0,g,100)
    D = (np.eye(g,k=1)-np.eye(g))[:-1]; w = np.full(g,dt); w[[0,-1]] /= 2
    Aub = np.vstack([D,-D]); r = np.r_[np.full(g-1,3*dt), np.full(g-1,8*dt)]
    for _ in range(20):
        v = [20.]
        for _ in list(idx)[1:]: v.append(min(30,max(0,v[-1]+rng.uniform(-6,2.5))))
        b = [(0,30)]*g
        for i,x in zip(idx,v): b[i] = (max(0,x-.3), min(30,x+.3))
        lo = linprog(w,A_ub=Aub,b_ub=r,bounds=b,method="highs").fun
        hi = -linprog(-w,A_ub=Aub,b_ub=r,bounds=b,method="highs").fun
        L,H = distance_bounds([i*dt for i in idx],v,8,3,30,.3)
        worst = max(worst,abs(L-lo),abs(H-hi))
    print(f"distance enclosure vs LP, max difference: {worst:.4f} m"); return worst > .01

if __name__ == "__main__":
    fails = [adaptive(A,"slope-certified adaptive"), adaptive(B,"curvature-certified adaptive"), general(), contradiction(), distance()]
    print("ALL TESTS PASSED" if not any(fails) else "SOME TEST FAILED"); raise SystemExit(int(any(fails)))
