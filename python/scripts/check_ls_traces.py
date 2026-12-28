"""Independent LS trace check for binomial-yao-orbitals, Python 3.10+ and SymPy.
Run with python check_ls_traces.py.  F2, F4 are the project's scaled
parameters.  We drop the constant pair energy F0, use one radial subshell,
and omit spin-orbit interactions.  No import from the project.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations
from sympy import Matrix, expand, factor, sqrt, symbols
from sympy.physics.wigner import wigner_3j

F2, F4 = symbols('F2 F4', real=True)
SCALES = {(1, 2): 25*F2, (2, 2): 49*F2, (2, 4): 441*F4}


def sectors(l, n):
    """Return the full Coulomb blocks in fixed (M_L, 2 M_S) sectors."""
    sites = [(m, s) for s in (1, -1) for m in range(l, -l-1, -1)]
    groups = defaultdict(list)
    for det in combinations(range(len(sites)), n):
        groups[tuple(map(sum, zip(*(sites[i] for i in det))))].append(det)

    @cache
    def angular(k, a, b):
        return ((-1)**abs(a)*(2*l+1)*wigner_3j(l,k,l,0,0,0)
                * wigner_3j(l,k,l,-a,a-b,b))

    @cache
    def v(i, j, a, b):
        (m,s),(p,t),(u,x),(w,y) = (sites[h] for h in (i,j,a,b))
        if s != x or t != y or m+p != u+w:
            return 0
        return sum(SCALES[l,k]*angular(k,m,u)*angular(k,w,p)
                   for k in range(2, 2*l+1, 2))

    def pairs(det):
        for r,t in combinations(range(n), 2):
            spectator = det[:r]+det[r+1:t]+det[t+1:]
            yield spectator, det[r], det[t], (-1)**(r+t-1)

    def element(left, right):
        return expand(sum(s*t*(v(i,j,a,b)-v(i,j,b,a))
                          for l0,i,j,s in pairs(left)
                          for r0,a,b,t in pairs(right) if l0 == r0))

    blocks = {}
    for label, dets in groups.items():
        h = Matrix([[element(a,b) for b in dets] for a in dets])
        assert h == h.T
        blocks[label] = h
    return blocks


def moment(blocks, L, S2, degree):
    """Inclusion-exclusion removes higher L and S from Tr(H**degree)."""
    def trace(m,s):
        h = blocks.get((m,s))
        return 0 if h is None else (h**degree).trace()
    return expand(trace(L,S2)-trace(L+1,S2)-trace(L,S2+2)+trace(L+1,S2+2))


def test_ls():
    for n, expected in [(2, {(1,2):-5,(2,0):1,(0,0):10}),
                        (3, {(0,3):-15,(2,1):-6,(1,1):0}),
                        (4, {(1,2):-15,(2,0):-9,(0,0):0})]:
        blocks = sectors(1,n)
        assert sum(h.rows for h in blocks.values()) == sum(
            (2*L+1)*(S2+1) for L,S2 in expected)
        for (L,S2), e in expected.items():
            assert moment(blocks,L,S2,0) == 1
            assert moment(blocks,L,S2,1) == e*F2
            assert moment(blocks,L,S2,2) == e**2*F2**2
        print(f'p^{n}  energies / F2:', list(expected.values()))
        if n == 3:
            h = blocks[1,1]
            print('p^3 (M_L, 2 M_S) = (1,1):',h)
            assert h.diagonal().tolist()[0] == [-3*F2]*2
            assert h.det().expand() == 0

    d = sectors(2,3)
    assert sum(h.rows for h in d.values()) == 120
    r,t,q = (moment(d,2,1,i) for i in range(3))
    assert r == 2
    print('d^3 doublet D: multiplicity, Tr H, Tr H^2 =',r,t,q)
    center = t/2
    rad = factor(q/2-center**2)
    assert center == 5*F2+3*F4
    assert expand(rad) == 193*F2**2-1650*F2*F4+8325*F4**2
    print('energies with F0 omitted:',center-sqrt(rad), 'and', center+sqrt(rad))
    print('All exact checks passed.')


if __name__ == '__main__':
    test_ls()
