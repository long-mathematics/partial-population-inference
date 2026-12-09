"""Check the three-class Vandermonde factorization exactly. Requires SymPy."""
from sympy import Matrix, Rational as Q, prod

p = [Q(1, 12), Q(1, 6), Q(1, 4)]
m = [1, 1, 3]
assert sum(a*b for a,b in zip(p,m)) == 1
q = [1 - v for v in p]
a = [w*v for w,v in zip(m,p)]
def distinct(n):
    return sum(w*(1-v**n) for w,v in zip(m,q))
h = Matrix(3,3,lambda i,j: distinct(i+j+1)-distinct(i+j))
assert h.det() == prod(a)*prod((q[j]-q[i])**2 for j in range(3) for i in range(j))
print("Exact discovery Hankel determinant:", h.det())
