"""Uniform SAIRS Lyapunov certificate. Python 3.12, exact rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
import json
import sys

ORDER = "mu nu gamma alpha delta_A delta_I beta_A beta_I".split()


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def power(n):
    return Q(2) ** n


def identities():
    # Verify the cleared entropy identity by polynomial interpolation.
    # Linear homogeneous in (U,F,H,T), degree <= 2 in each of x,u,v.
    for j in range(4):
        U, F, H, T = (int(j == k) for k in range(4))
        for x, u, v in product(range(1, 4), repeat=3):
            ds = -U*(x-1) - x*(F*(u-1) + H*(v-1)) + T
            da = x*(F*u + H*v) - (F+H)*u
            di = H*(u-v)
            lhs = (x-1)*u*v*ds + x*(u-1)*v*da + x*u*(v-1)*di
            rhs = (-(U+T)*(x-1)**2*u*v + T*(x-1)*x*u*v
                   - x*H*(x*v*v + u*u - (x+1)*u*v))
            check(lhs == rhs, 'entropy identity')
    # Write B=d*e. After clearing denominators, degree <= 4 per variable.
    for B, f, j in product(range(-2, 3), repeat=3):
        det = B-f*j
        K = B+det
        num, den = K+f*f, K+j*j
        check(4*B*num*den - (f*den+j*num)**2 == 4*B*det*(num+den),
              'dissipation determinant identity')


def grid():
    # Each beta_I ceiling is valid at the least favorable corner.
    cuts = [(-48, -40, -32, -24), (-48, -40, -32, -24, -16, -8, -2),
            (2, 10, 18, 26, 34, 42, 48)]
    pairs = [list(zip(a, a[1:])) for a in cuts]
    for (v, V), (a, A), (p, P) in product(*pairs):
        q = min(48, p + v - A - 1)
        if q > -48:
            yield ((-48, 0), (v, V), (25, 48), (a, A),
                   (-23, -1), (0, 1), (p, P), (-48, q))


def boxes():
    close = (('1/16', '1/8'), ('1/8', '1/4'), ('7/8', 2),
             ('1/16', '1/8'), ('1/2', '3/4'), ('7/8', 1),
             (Q(9, 8) + power(-48), 2), ('9/8', '5/4'))
    fast = ((power(-48), '1/4'), ('1/4', '3/8'), (8, power(48)),
            ('1/32', '1/16'), ('1/2', '3/4'), (1, 2), (4, 8), (9, 24))
    for name, rates in [('Threshold', close), ('Fast', fast)]:
        yield name, tuple((Q(l), Q(r)) for l, r in rates), 0
    for row in grid():
        check(row[5] == (0, 1), 'reference slice')
        log_volume = prod(r-l for j, (l, r) in enumerate(row) if j != 5)
        yield 'Grid', tuple((power(l), power(r)) for l, r in row), log_volume


def certify(box):
    # Suffix 0 denotes lower endpoints, 1 denotes upper endpoints.
    ((m0,m1), (n0,n1), (g0,g1), (a0,a1),
     (D0,D1), (E0,E1), (p0,p1), (q0,q1)) = box
    check(len(box) == 8 and all(0 < l < r for l, r in box), 'box')
    check(p0 > E1 and n1 < D0 and D1 < E0, 'rate ordering')
    b0, b1 = E0+m0, E1+m1
    h0, h1 = a0+D0+m0, a1+D1+m1
    G0, G1 = g0+m0, g1+m1
    check(G0**2 > n1*h1, 'monotonicity in mu')
    # S* is fractional linear in alpha. R0 decreases in mu by the test above.
    S1 = max((a+D1+m1)/(p0+a*q0/b1) for a in (a0,a1))
    S0 = h0/(p1+a1*q1/b0)
    Rlo = (g0+m1)/((g0+m1+n1)*S1)
    check(Rlo > 1, 'endemic branch')
    A0 = G0*(1-1/Rlo)/(h1+g1*(1+a1/b0))
    A1 = min(Q(1), G1/(h0+g0*(1+a0/b1)))
    I0, I1 = a0*A0/b1, min(Q(1), a1*A1/b0)
    Rmin = (D0*A0+E0*I0+n0*S0)/G1
    Rmax = min(Q(1), (D1*A1+E1*I1+n1*S1)/G0)
    eq = ((S0,S1), (A0,A1), (I0,I1), (Rmin,Rmax))
    check(all(0 < x <= y <= 1 for x,y in eq), 'equilibrium')
    # H < pi*(mu+c), c <= delta_A + alpha and H < alpha*beta_I/beta_A.
    pi = a1*q1/(b0*p0+a1*q1)
    rho = Q(99,100)*n0/(G1+n0)
    supply = Q(99,100)*g0*n0/(g0+m1+n0)
    margin = max(m0*(1-pi)+supply-pi*(D1+a1),
                 m0+supply-a1*q1/p0)
    check(0 < rho < 1 and margin > 0, 'entropy dissipation')
    # The triangular change w=i-lambda*r removes the input from w'.
    u0, u1 = D0-n1, D1-n0
    f0, f1 = E0-D1, E1-D0
    v0, v1 = D0+G0, D1+G1
    k0, k1 = a0+b0, a1+b1
    lam = a1/u0
    d0, d1 = v0-lam*f1, v1
    e0, e1 = k0, k1+lam*f1
    check(d0 > 0 and e0 > 0, 'positive diagonal')
    # det of the linear filter is unchanged by the triangular substitution.
    det0, det1 = v0*k0+a0*f0, v1*k1+a1*f1
    K0, K1 = d0*e0+det0, d1*e1+det1
    h_abs = lam*(d1+u1+k1)
    Ymax = (K1+f1**2)/K0
    det_min = d0*e0*det0*(2*K0)/(K1+h_abs**2)**2
    trace_max = d1 + Ymax*e1
    # Lower bound for the smallest eigenvalue of the dissipation matrix.
    eta = min(margin, g0*det_min/(u1*trace_max))
    decay = eta/(4*max(2,1+2*lam**2))
    check(det_min > 0 and decay > 0, 'uniform decrease')
    return eq, (Rlo, rho, margin, d0, e0, det_min, decay)


def main():
    identities()
    cases = list(boxes())
    for (_, a, _), (_, b, _) in combinations(cases, 2):
        check(any(r <= x or y <= l for (l,r),(x,y) in zip(a,b)),
              'overlapping interiors')
    total = Q(0)
    reports = []
    for label in ('Threshold', 'Fast', 'Grid'):
        group = [(b,v) for name,b,v in cases if name == label]
        results = [certify(b) for b,_ in group]
        volume = sum(prod(r-l for l,r in b) for b,_ in group)
        total += volume
        hull = [[min(row[j][0] for row,_ in results),
                 max(row[j][1] for row,_ in results)] for j in range(4)]
        bounds = list(map(min, zip(*(metrics for _,metrics in results))))
        report = dict(name=label, count=len(group), boxes=[b for b,_ in group],
                      volume=volume, equilibrium_SAIR=hull,
                      lower=dict(zip('R0 rho margin d e det_Q decay'.split(),bounds)))
        if label == 'Threshold':
            check(bounds[0] == 1+Q(4,5)*power(-48), 'threshold distance')
        elif label == 'Fast':
            # The comparison uses the subbox with gamma >= 1024.
            box = group[0][0]
            (mu,nu,gamma,alpha,da,di,pa,pi) = box
            check(gamma[0] < 1024 < gamma[1], 'nonempty comparison')
            Jlo = alpha[0]/(alpha[1]+di[1]+mu[1])
            Cmin = 1024*Jlo*(di[0]-da[1])/(4*da[1])
            check(Cmin > mu[1]+nu[1], 'diagonal test comparison')
            # Supplementary sufficient bounds for arbitrary gamma >= 8,
            # beta_A >= 4 and 0 < beta_I <= 6 beta_A in this family.
            g = gamma[0]
            check(g/(g+nu[1])*pa[0] > alpha[1]+da[1]+mu[1], 'extended R0')
            pi_max = 6*alpha[1]/(di[0]+6*alpha[1])
            check(Q(99,100)*g*nu[0]/(g+mu[1]+nu[1]) >
                  pi_max*(da[1]+alpha[1]), 'extended dissipation')
            report['diagonal_C_min_gamma_ge_1024'] = Cmin
        else:
            report['log2_slice_volume'] = sum(v for _,v in group)
        reports.append(report)
    print(json.dumps(dict(order=ORDER, groups=reports,
          certificate='S* times three entropies plus gamma*(r^2+Y*w^2)/(2*u)',
          coordinates='s=S-S*, r=R-R*, i=I-I*, w=i-alpha*r/u, u=delta_A-nu',
          weight='Y=(K+f^2)/(K+j^2), K=d*e+det, f=delta_I-delta_A, j=alpha*(d-u-k)/u',
          derivative='Vdot <= -decay * squared Euclidean distance on R >= 0.99*nu/(gamma+mu+nu)',
          uniqueness='I*=alpha*A*/b, S*=h/B, A*=G*(1-1/R0)/(h+gamma*(1+alpha/b))'),
          default=str, separators=(',',':')), file=sys.stderr)
    print(json.dumps({'interval':[str(total),str(total)]}))


if __name__ == '__main__':
    main()
