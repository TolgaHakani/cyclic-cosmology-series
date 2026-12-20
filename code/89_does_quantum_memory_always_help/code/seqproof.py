"""Exact identity check for the fixed-final-X receiver, Python stdlib only.

Set (r,k) and (u,v) independently to ((1-a^2)/(1+a^2),2a/(1+a^2))
and its counterpart for b. After multiplying the identity by
(1+a^2)^4 (1+b^2)^4 the degrees in a,b,x are at most 8,8,4.
Thus 9*9*5 exact evaluations on a Cartesian product prove the identity
by polynomial interpolation. The missing circle points follow by continuity.
"""
from fractions import Fraction as F
from certificate import det, need


def circle(i):
    a = F(i, 3)
    return (1-a*a)/(1+a*a), 2*a/(1+a*a)


def test(r, k, u, v, x):
    # Construct xI + 3(W-D) directly in 2x2 blocks with first Z diagonal.
    M = [[F(0) for j in range(4)] for i in range(4)]
    for i, sign in enumerate((1,-1)):
        for j, q in enumerate((1,-1)):
            row = 2*i+j
            M[row][row] = x+3+q*k-sign*2*u
            M[row][2*i+1-j] = (2-sign*3*u)*r
            M[row][2*(1-i)+j] = -2*v*k*q
    y, z = r*r, u*u
    poly = (x**4+12*x**3+2*(22+y-13*z*y)*x**2
            +12*(4+y-5*z*y)*x+5*y*(1-z)*(8-(3+5*z)*y))
    need(det(M)==poly, 'sequential determinant identity failed')


def main():
    count = 0
    for i in range(-4,5):
        for j in range(-4,5):
            for x in range(5):
                test(*circle(i), *circle(j), x)
                count += 1
    print('PASS. det(xI+3(W-D)) identity by rational interpolation.')
    print('Degree bounds: 8, 8, 4. Exact evaluations:',count)
    print('Fixed final X only. Classical data only after the third record.')


if __name__=='__main__':
    main()
