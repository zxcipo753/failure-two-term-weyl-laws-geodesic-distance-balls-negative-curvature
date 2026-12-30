#!/usr/bin/env python3
"""Finite checks for the geometry, action inverse, and cluster estimates.

Python standard library only.

The exact and floating-point checks are named separately. No numerical test
certifies an open identity, C-infinity convergence, or spectral asymptotics.
"""
from fractions import Fraction as F
from itertools import product
from math import (asinh, cos, cosh, exp, fsum, hypot, pi, sin, sinh,
                  sqrt, tan, tanh)


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def close(a, b, tol=2e-10):
    check(abs(a - b) <= tol * max(1.0, abs(a), abs(b)), (a, b, tol))


IDENTITY = ((1, 0), (0, 1))


def row(v, matrix):
    return tuple(v[0] * a + v[1] * b for a, b in zip(*matrix))


def mul(a, b):
    return tuple(row(v, b) for v in a)


def determinant(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def exact_screen():
    # In (j, sqrt(2) j') coordinates all entries are rational.
    free = ((3, 2), (4, 3))
    reset = ((-1, 0), (F(7, 2), -1))
    step = mul(reset, free)
    powers = [IDENTITY]
    for _ in range(6):
        powers.append(mul(powers[-1], step))
    check(determinant(step) == 1 and step[0][0] + step[1][1] == 1, "screen")
    check(powers[3] == ((-1, 0), (0, -1)) and powers[6] == IDENTITY,
          "six returns")
    for j in range(6):
        check(row((3, 2), powers[j]) == tuple(-x for x in powers[j+1][0]),
              "endpoint direction")
        check(determinant(powers[j]) == 1, "Wronskian")
    # Row lines (1,r) M^j for r=tanh(t)/sqrt(2), with endpoints 0 and 2/3.
    # A strict interior interval already covers the projective line.
    lo, hi = F(1, 25), F(3, 5)
    x, y = row((1, lo), powers[5])
    check(y/x == F(94, 187) and lo < y/x < hi, "reduced arc overlap")
    endpoints = set()
    for a in powers[:6]:
        for x in (lo, hi):
            p, q = row((1, x), a)
            if p:
                endpoints.add(F(q, p))
    ends = sorted(endpoints)
    # Coverage count is constant on each complementary open arc.
    probes = [(1, z) for z in ends + [(a+b)/2 for a, b in zip(ends, ends[1:])]
              + [ends[0]-1, ends[-1]+1]] + [(0, 1)]
    counts = []
    for v in probes:
        count = 0
        for j in range(6):
            x, y = row(v, powers[6-j])
            if x and lo < F(y, x) < hi:
                count += 1
        counts.append(count)
    check(min(counts) >= 1, "interior coverage")
    # The subsequent Riccati comparisons use rational upper bounds.
    bound = 1 / (10 * F(11, 100)) + F(11, 2000)
    check(bound < F(92, 100), "plateau comparison")
    top = (F(92, 100)+F(1, 4)) / (1+F(92, 100)*F(1, 4))
    check(top**2 < F(245, 256) < F(5, 4), "curvature bracket")
    print("PASS exact   axial reset, order six, projective interval coverage,"
          " Riccati bracket")


def exact_square():
    # The endpoint rows fix one entry of each transfer. Choose rational
    # unimodular representatives. This checks the reset algebra, not
    # realization by a particular Jacobi equation.
    B = F(12, 5)
    for theta in (F(0), F(1, 5), F(1, 100)):
        rows = [(F(1), F(0)), (F(0), B), (-F(1), theta*B), (theta, -B)]
        lengths = [B, B, B*(1-theta**2), B]
        if theta:
            check(all(determinant((rows[j], rows[i])) != 0
                      for j in range(4) for i in range(j)), "distinct lines")
        transfers, departures, arrivals = [], [], []
        for j, b in enumerate(lengths):
            x, y = rows[j], rows[(j+1) % 4]
            check(determinant((x, y)) == b, "endpoint determinants")
            a = d = F(13, 5)
            P = ((a, b), ((a*d-1)/b, d))
            initial = (x, tuple((v-a*u)/b for u, v in zip(x, y)))
            terminal = mul(P, initial)
            check(determinant(initial) == 1 and terminal[0] == y,
                  "Jacobi interpolation")
            check(terminal[1] == tuple((d*v-u)/b for u, v in zip(x, y)),
                  "arrival derivative")
            transfers.append(P)
            departures.append(initial[1])
            arrivals.append(terminal[1])
        total = IDENTITY
        for j in range(4):
            i = (j+1) % 4
            difference = tuple(x-y for x, y in zip(arrivals[j], departures[i]))
            check(determinant((rows[i], difference)) == 0, "reset direction")
            scale = next(x/y for x, y in zip(difference, rows[i]) if y)
            check(scale > 0, "positive reset")
            if not theta:
                check(scale == 2*F(13, 5)/B, "symmetric reset")
            total = mul(((1, 0), (-scale, 1)), mul(transfers[j], total))
        check(total == IDENTITY, "four returns")
    print("PASS exact   square endpoint rows, derivative jumps and return")


def exact_interpolation():
    # Rational samples of the quadratic terms in (30)--(38).
    # U=cosh(ell), V=sinh(ell), u=cosh(s), v=sinh(s).
    for w in (F(1, 3), F(2, 3), F(4, 5)):
        U, V = (1+w*w)/(1-w*w), 2*w/(1-w*w)
        u, v = F(5, 4), F(3, 4)
        H, Hp = v/V, u/V
        A, Ap = (u/U-H)/2, (v/U-Hp)/2
        for h in (F(1), F(3, 4), F(1, 10)):
            # tan(omega/2)=h. The two angles are pi-omega and omega.
            c = (2*h*h/(1+h*h), 2/(1+h*h))
            gaps = [x/(2*U*V) for x in c]
            ms = [(V/U)**2/((V/U)**2+t*t) for t in (1/h, h)]
            for i, m in enumerate(ms):
                check(U/V-U*V/(m+V*V) == gaps[i], "terminal shape gap")
                for t in (F(0), F(1, 4), F(1)):
                    B, Bp = H+t*c[i]*A, Hp+t*c[i]*Ap
                    check(B > 0 and Hp*B-H*Bp == t*gaps[i], "Wronskian")
                    # Differentiate B'/B in t, at fixed s.
                    check(c[i]*(Ap*B-A*Bp) == -gaps[i], "shape derivative")
                    # B''=B, so (B'/B)' + (B'/B)^2=1.
                    check((B*B-Bp*Bp)/B**2+(Bp/B)**2 == 1, "Riccati")
            if h != 1:
                m, n = ms
                x = v*v
                divided = (m*(1-m)/(m+x)-n*(1-n)/(n+x))/(m-n)
                check(divided-x*(1+x)/((m+x)*(n+x)) == -1,
                      "transverse curvature")
            for a in (F(0), F(1, 5), F(1), F(-2)):
                X = ((1-a*a)/(1+a*a), h*2*a/(1+a*a))
                check(sum(D*z*z for D, z in zip(gaps, X)) == gaps[0],
                      "ellipse cancellation")
    print("PASS exact   complementary angles, curvature, ellipse and moving fields")


def exact_eikonal():
    # Work in a g0-orthonormal coframe. Sample the three differentials
    # dr0, dr+, ds in the uncorrected affine blend. This tests the
    # general conformal normalization only. The Riccati correction above
    # is checked separately.
    def unit(p, q):
        d = 1+p*p+q*q
        return ((1-p*p-q*q)/d, 2*p/d, 2*q/d)

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    ds = (F(11, 10), F(-1, 7), F(1, 17))
    intervals = 0
    for n, j, k in product((5, 17, 41, 113), range(6), range(-3, 4)):
        r0 = unit(F(1, n), F(-2, n))
        rp = unit(F(1, n)+F(k, n**2), F(-2, n)+F(1, n**2))
        t = F(j, 5)
        change = 6*t*(1-t)*F(k, n**3)   # lambda' times D_+
        blended = tuple((1-t)*x+t*y for x, y in zip(r0, rp))
        gap = tuple(y-x for x, y in zip(r0, rp))
        gradient = tuple(x+change*y for x, y in zip(blended, ds))
        m = (-t*(1-t)*dot(gap, gap)+2*change*dot(blended, ds)
             + change**2*dot(ds, ds))
        check(dot(r0, r0) == dot(rp, rp) == 1, "unit input eikonals")
        check(1+m > 0 and dot(gradient, gradient)/(1+m) == 1, "eikonal")
        if j in (0, 5):
            check(m == 0, "strip ends")
        intervals += 1
    # Auxiliary equal-angle scale check for (32) near the H-circle.
    for Q in (16, 32, 64, 128, 1024, 4096):
        H = F(2, 3)
        delta_shape = F(3, Q**2)
        P = H+delta_shape*F(1, 5)
        for i in range(9):
            u = unit(F(i, 9), F(-1, 9))
            z = unit(F(1, 7), F(i, 11))
            x = tuple(H*a+b/Q for a, b in zip(u, z))
            error = delta_shape*(1-dot(x, x)/(H*P))/2
            check(abs(error)*Q**3 < 10, "tube value scaling")
    print("PASS exact   %d eikonal interpolations and radial value cancellation"
          % intervals)


def exact_loss():
    for b in (1, 2, 5, 25, 45):
        for length in range(1, 6):
            for terms in product((1, 2, b, b+1, 2*b+1), repeat=length):
                cost = max(0, length-b) + sum(max(0, j-b) for j in terms)
                check(cost <= max(0, sum(terms)-b), "chain rule")
    for a in (400, 401, 777, 1000, 3000):
        d = 60*a+1
        for i in range(61):
            interpolated = -a*(1-F(i, d)) + i
            check(interpolated <= -a+i+1, "low norm interpolation")
        check(-2*a+122 < -F(3, 2)*(a+1), "bootstrap exponent")
    check(85-2000//2 < -600, "smoothing tail")
    for dim in range(2, 20):
        # Cell mass, second moment and the first-moment error in (41)--(42).
        check((dim-3)+2 == dim-1 and (dim-1)+(dim-3) == 2*(dim-2),
              "cell powers")
    print("PASS exact   chain-rule exponents, smoothing, bootstrap,"
          " cell/cluster powers")


def e(x):
    return exp(-1.0/x) if x > 0 else 0.0


def transition(x):
    return e(x)/(e(x)+e(1-x))


def jacobi_step(y, v, dt, q0, qm, q1):
    # Explicit fourth-order Runge–Kutta for Y''=qY.
    a, b = v, q0*y
    c, d = v+dt*b/2, qm*(y+dt*a/2)
    f, g = v+dt*d/2, qm*(y+dt*c/2)
    i, j = v+dt*g, q1*(y+dt*f)
    return y+dt*(a+2*c+2*f+i)/6, v+dt*(b+2*d+2*g+j)/6


def surface_rays():
    R, L = asinh(2), 2*asinh(1)
    c = tanh(L/2)/tanh(R)
    goal = 7*sqrt(5)/16
    close(-cosh(L)+goal*sinh(L)/c, 0.5)
    n = 2048
    dt = R/n
    def profile(r):
        return transition((r-.06)/.04)*transition((1.32-r)/.12)
    coeff = [profile(i*dt/2) for i in range(2*n+1)]
    def end(a):
        y, v = 0., 1.
        for i in range(0, 2*n, 2):
            y, v = jacobi_step(y, v, dt, 1-a*coeff[i],
                               1-a*coeff[i+1], 1-a*coeff[i+2])
        return v/y
    left, right = 0., .99
    check(end(left) > goal > end(right), "shooting bracket")
    for _ in range(44):
        mid = (left+right)/2
        if end(mid) > goal:
            left = mid
        else:
            right = mid
    close(end(mid), goal)
    print("PASS numeric smooth radial shooting a=%.10f, kappa=%.10f"
          % (mid, end(mid)))


def simpson(values, width):
    n = len(values)-1
    check(n > 0 and n % 2 == 0, "Simpson subdivision")
    return width/(3*n)*(values[0]+values[-1]+4*fsum(values[1:n:2])
                         +2*fsum(values[2:n:2]))


def smooth_axis(Q=256, eta=1e-6, M=3):
    # Integrate the narrow smooth impulse on its own mesh. Use the exact
    # q=1 continuation outside, then quadrature on the two meshes separately.
    n = 1024
    density = [e(1-(i/(2*n))**2) for i in range(2*n+1)]
    mass = simpson(density, 1.)
    q = [1.+M*x/(eta*mass) for x in density]
    u, du, v, dv = 1., 0., 0., 1.
    near = [(u, du, v, dv, q[0])]
    for i in range(0, 2*n, 2):
        coeff = q[i:i+3]
        u, du = jacobi_step(u, du, eta/n, *coeff)
        v, dv = jacobi_step(v, dv, eta/n, *coeff)
        near.append((u, du, v, dv, q[i+2]))

    def frame(b, u=u, du=du, v=v, dv=dv):
        # Freeze the fundamental matrix at the end of the impulse.
        c, s = cosh(b-eta), sinh(b-eta)
        return (u*c+du*s, u*s+du*c, v*c+dv*s, v*s+dv*c, 1.)
    u1, du1, v1, dv1, _ = frame(1.)
    sigma = tan(pi/(2*Q))*v1/u1
    sig2 = sigma*sigma
    def E2(state):
        x, _, y, _, _ = state
        return sig2*x*x+y*y

    far = [frame(eta+(1-eta)*i/65536) for i in range(65537)]
    for x, dx, y, dy, _ in near[::16]+far[::256]:
        close(x*dy-dx*y, 1.)
    near2, far2 = list(map(E2, near)), list(map(E2, far))
    def integral(offset, power=1):
        return 2*fsum(simpson([(t-offset)**(-power) for t in mesh], width)
                      for mesh, width in ((near2, eta), (far2, 1-eta)))

    I0 = integral(0.)
    close(sigma*I0, pi*(1-1/Q), 2e-9)
    ratio = 2*sig2*integral(0., 2)/I0
    check(0. < ratio < 1., "transverse sign")
    # Use offsets a_i-1 to avoid cancellation near the small turning height.
    offsets = [sig2*i*1e-5 for i in (1, 2, 3)]
    fs = [(pi*(1-1/Q)/integral(o))**2 for o in offsets]
    largest = -float("inf")
    for state in near[::16]+far[::128]:
        x, dx, y, dy, k = state
        h = E2(state)
        dh = 2*(sig2*x*dx+y*dy)
        ddh = 2*(sig2*dx*dx+dy*dy+k*h)
        for i, a in enumerate(offsets):
            z = h-a
            radial = -.5*ddh/z+.25*(dh/z)**2+fs[i]/z**2
            largest = max(largest, radial)
            for j in range(i):
                other = h-offsets[j]
                sec = (-dh**2/(4*z*other)
                       +(fs[i]/z-fs[j]/other)/(offsets[j]-a))
                largest = max(largest, sec)
    check(largest < 0., "sampled axial curvature")
    print("PASS numeric Q=%d smooth impulse, 2 sigma^2 I'/I=%.9f,"
          " largest sampled axis K=%.8g" % (Q, ratio, largest))
    # The fixed-strip clearance estimate uses its own larger Q.
    Q = 2**18
    sigma = tan(pi/(2*Q))*v1/u1
    delta_shape = sigma*sigma*u1/(v1*(sigma*sigma*u1*u1+v1*v1))
    for i in range(81):
        b = 2/3+i/(12*80)
        u, du, v, dv, _ = frame(b)
        H, Hp = v/v1, dv/v1
        A = (u/u1-H)/2
        P, Pp = H+delta_shape*(u*v1-v*u1), Hp+delta_shape*(du*v1-dv*u1)
        close((Hp*P-H*Pp)/delta_shape, 1., 2e-4)
        check(H > .5 and .01 < A < .1, "strip comparison")
        check(abs(P-H) < .0005/Q, "first variation of normals")
        gap = 2*A*sin(pi/(2*Q))
        check(min(gap, 2*H*sin(pi/Q)-gap) >= 1/(50*Q), "strip separation")
    print("PASS numeric normal Wronskian and scaled strip clearances")


def action_tests():
    # Verify the cut formula underlying (27) by independent trigonometric
    # quadrature on the cuts. After t=a+(beta-a)sin^2 u the singularity
    # cancels against dt. Use both separated and closely grouped nodes.
    for k in (2, 3, 5, 8):
        for spacing in (.05, 2**-18):
            nodes = [1+i*spacing for i in range(k)]
            roots = [a+spacing*(.2+.4*(i+1)/k) for i, a in enumerate(nodes)]
            for dist in (.65, 3., 30.):
                w = nodes[-1]+dist*spacing
                check(w > roots[-1], "test point must be above every cut")
                truth = 1.
                for a, b in zip(nodes, roots):
                    truth *= sqrt((w-b)/(w-a))
                parts = []
                for i, (a, b) in enumerate(zip(nodes, roots)):
                    summands = []
                    for n in range(256):
                        angle = pi*(n+.5)/512
                        t = a+(b-a)*sin(angle)**2
                        val = (b-a)*cos(angle)**2/(w-t)
                        for j, (aa, bb) in enumerate(zip(nodes, roots)):
                            if i != j:
                                val *= sqrt((t-bb)/(t-aa))
                        summands.append(val)
                    parts.append(fsum(summands)/256)
                close(truth+fsum(parts), 1., 2e-9)
    for Q in (2, 3, 4, 5, 7, 8, 16, 63, 64, 256):
        r = F(Q-1, Q)
        check(2*Q*r/2 == Q-1, "angle period")
        check(all((n*r/2).denominator > 1 for n in range(2, 2*Q, 2)),
              "least period")
        uv = [(cos(i*pi*float(r)), sin(i*pi*float(r))) for i in range(2*Q)]
        for j, (x, y) in enumerate(uv):
            h = tan(pi/(2*Q))
            y2 = h*sin(j*pi/Q)
            close((1-cos(pi/Q))*x*x+(1+cos(pi/Q))*y2*y2, 1-cos(pi/Q))
            if Q == 4 and j == 1:
                # This pair is parallel despite the nonzero clearance.
                close(x, -y)
                close(y2, h*cos(j*pi/Q))
            for sign in (-1, 1):
                # Minimize the squared normalized distance over the whole
                # affine segment 0 <= z <= 1 for each sampled Q,j and sign.
                C, S = cos(j*pi/Q), sin(j*pi/Q)
                dx, dy = h*C, S/h
                px, py = sign*S, sign*C
                z = max(0., min(1., -(px*dx+py*dy)/(dx*dx+dy*dy)))
                check(hypot(px+z*dx, py+z*dy) > 1e-9,
                      "complementary chord clearance")
                close(x+uv[(j+sign) % (2*Q)][0],
                      (1-cos(pi/Q))*x-sign*sin(pi/Q)*y)
                close(y2+h*sin((j+sign)*pi/Q),
                      (1+cos(pi/Q))*y2+sign*sin(pi/Q)*h*cos(j*pi/Q))
            a, b = uv[j-1]
            close(hypot(x+a, y+b), 2*sin(pi/(2*Q)))
    print("PASS mixed   action cuts, winding, ellipse and chord clearance")


if __name__ == "__main__":
    exact_screen()
    exact_square()
    exact_interpolation()
    exact_eikonal()
    exact_loss()
    surface_rays()
    smooth_axis(Q=2)
    smooth_axis()
    action_tests()
    print("Finite checks only. See main.tex for the analytic proofs.")
