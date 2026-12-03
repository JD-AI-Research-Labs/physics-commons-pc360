"""Dressed swap: scalar quadrature vs direct, nonsecular 4x4 Redfield ODE."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import dawsn

# Basis (00, 10, 01, 11); times, angular frequencies and rates use T=1.
T = 1.0
slew = 2*np.pi
omega = 15.0
center, sigma = 7.0, 10.0
beta = 2*center/sigma**2
p = 1/(1+np.exp(beta*omega))
I = np.eye(4)
X = I[[1,0,3,2]]
bad = np.diag([0,1,0,1])
rho0 = np.diag([1-p,p,0.,0.]).astype(complex)


def response(nu):
    x = (nu-center)/(np.sqrt(2)*sigma)
    return 0.5*np.exp(-x*x) + 1j*dawsn(x)/np.sqrt(np.pi)


def setup(t, marker=True):
    strength = slew*min(t,T-t)
    angle = slew*t*t/2 if t <= T/2 else np.pi/2 - slew*(T-t)**2/2
    shift = slew*t if marker else 0
    return strength, angle, shift


def scalar(t, marker=True, frozen=False, second_sign=1):
    a, angle, shift = setup(t, marker)
    if frozen:
        a, shift = 0., 0.
    plus = np.exp(1j*angle)
    minus = plus.conjugate()
    ground = -1j*np.sin(angle)*(plus*response(shift-omega-a)
                                - minus*response(shift-omega+a))
    excited = 1j*np.sin(angle)*(minus*response(-omega+a-second_sign*shift)
                                - plus*response(-omega-a-second_sign*shift))
    return float((1-p)*ground.real+p*excited.real)


def integrate_scalar(marker=True, frozen=False, second_sign=1):
    return sum(quad(scalar, lo, hi, args=(marker,frozen,second_sign), epsabs=1e-13)[0]
               for lo,hi in [(0,T/2),(T/2,T)])


def matrices(t, phase=0, marker=True):
    a, _, shift = setup(t, marker)
    h = np.diag([shift,omega,omega,2*omega+shift]).astype(complex)
    h[2,1] = a*np.exp(1j*phase)
    h[1,2] = h[2,1].conjugate()
    energies, u = np.linalg.eigh(h)
    x = u.conj().T @ X @ u
    b = u @ (x*response(energies[None,:]-energies[:,None])) @ u.conj().T
    return h,b


def dynamics(t, y, coupling, phase, marker, tangent):
    h,b = matrices(t, phase, marker)
    def coherent(r):
        return -1j*(h@r-r@h)
    def dissipative(r):
        d = b@r@X-X@b@r
        return d + d.conj().T  # valid on the Hermitian states evolved here
    if tangent:
        r, dr = y.reshape(2,4,4)
        return np.array([coherent(r),coherent(dr)+dissipative(r)]).ravel()
    r = y.reshape(4,4)
    return (coherent(r)+coupling*dissipative(r)).ravel()


def full_ode(coupling=0, phase=0, marker=True, tangent=False):
    y = (np.array([rho0,0*rho0]) if tangent else rho0).ravel()
    for lo,hi in [(0,T/2),(T/2,T)]:
        sol = solve_ivp(dynamics,(lo,hi),y,args=(coupling,phase,marker,tangent),
                        atol=2e-13,rtol=2e-11,method="DOP853")
        assert sol.success
        y = sol.y[:,-1]
    result = y.reshape(-1,4,4)[-1]
    trace = np.trace(result).real
    assert abs(trace-(0 if tangent else 1)) < 1e-10
    assert np.max(abs(result-result.conj().T)) < 2e-11
    return np.trace(bad@result).real, np.linalg.eigvalsh(result).min()


def qutrit_check():
    marker = np.diag([1,0,-1,0,-1,1,-1,1,0])
    exchange = np.zeros((9,9))
    exchange[1,3] = exchange[3,1] = 1
    for op in [marker,exchange]:
        tensor = op.reshape(3,3,3,3)
        assert np.allclose(tensor.trace(axis1=0,axis2=2),0)
        assert np.allclose(tensor.trace(axis1=1,axis2=3),0)
    hs = np.diag([0,omega,43])
    ha = np.diag([0,omega,47])
    h0 = np.kron(hs,np.eye(3))+np.kron(np.eye(3),ha)
    bath = np.kron(np.array([[0,1,0],[1,0,0],[0,0,0]]),np.eye(3))
    r0 = np.zeros((9,9),complex)
    r0[0,0], r0[3,3] = 1-p,p
    def rhs(t,y):
        a,_,shift = setup(t)
        h = h0+shift*marker+a*exchange
        energies, u = np.linalg.eigh(h)
        b = u @ ((u.conj().T@bath@u)*response(energies[None,:]-energies[:,None])) @ u.conj().T
        r,dr = y.reshape(2,9,9)
        d = b@r@bath-bath@b@r
        return np.array([-1j*(h@r-r@h),-1j*(h@dr-dr@h)+d+d.conj().T]).ravel()
    y = np.array([r0,0*r0]).ravel()
    for lo,hi in [(0,T/2),(T/2,T)]:
        sol = solve_ivp(rhs,(lo,hi),y,method="DOP853",rtol=2e-11,atol=2e-13)
        assert sol.success
        y = sol.y[:,-1]
    direct = y.reshape(2,9,9)[1,3:,3:].trace().real
    target = integrate_scalar(second_sign=-1)
    print(f"traceless interaction, qutrits  coefficient {direct:.12f}"
          f"  9x9 tangent residual {abs(direct-target):.2e}")
    assert abs(direct-target) < 3e-10
    assert target > 0


def bounded_quadrature(n=256):
    # Positive Dawson series + Taylor sin/cos, for a conservative enclosure.
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec = 60
        pi = D("3.14159265358979323846264338327950288419716939937510582097494")
        s = 2*pi
        moment = 1/(D(10)*(2*pi).sqrt())
        prob = 1/(1+D("2.1").exp())
        def trig(t, odd):
            term = t if odd else D(1)
            total = term
            for j in range(1,36):
                m = 2*j+int(odd)
                term *= -t*t/(m*(m-1))
                total += term
            return total
        def half(nu):
            x = (nu-7)/(D(10)*D(2).sqrt())
            y = x*x
            term = total = D(1)
            for m in range(1,61):
                term *= y/m
                total += term/(2*m+1)
            return (-y).exp()/2, x*(-y).exp()*total/pi.sqrt()
        midpoint = D(0)
        for j in range(n):
            t = D(2*j+1)/(2*n)
            a = s*min(t,1-t)
            angle = s*t*t/2 if t <= D("0.5") else pi/2-s*(1-t)**2/2
            ss, cc = trig(angle,True), trig(angle,False)
            g1, g2 = half(s*t-15-a), half(s*t-15+a)
            e1, e2 = half(-15+a-s*t), half(-15-a-s*t)
            ground = ss*(ss*(g1[0]+g2[0])+cc*(g1[1]-g2[1]))
            excited = ss*(ss*(e1[0]+e2[0])-cc*(e1[1]-e2[1]))
            midpoint += ((1-prob)*ground+prob*excited)/n
        err = (s+4*s*moment)/(4*n) + D("1e-12")
        return float(midpoint-err), float(midpoint+err)


def main():
    print(f"T {T:g}  s {slew:.9f}  g {slew:.9f}  beta {beta:g}"
          f"  omega {omega:g}  thermal p {p:.9f}")
    for frequency in [1,8,15,22,25]:
        assert abs(response(-frequency).real/response(frequency).real
                   - np.exp(-beta*frequency)) < 1e-13
    grad = integrate_scalar()
    zero_marker = integrate_scalar(marker=False)
    frozen = integrate_scalar(frozen=True)
    print(f"global first-order coefficient {grad:.12f}")
    print(f"bare fixed dissipator {frozen:.12f}  zero-marker exchange {zero_marker:.12f}")
    assert grad > 0 and abs(grad-frozen)>1e-2
    for marker, phase, target in [(True,0,grad),(True,0.83,grad),(False,0,zero_marker)]:
        direct, _ = full_ode(phase=phase,marker=marker,tangent=True)
        print(f"tangent ODE marker={int(marker)} phase={phase:.2f}"
              f"  coefficient {direct:.12f}  residual {abs(direct-target):.2e}")
        assert abs(direct-target) < 3e-10
    for coupling in [1e-2,1e-3,1e-4]:
        error, eigen_min = full_ode(coupling=coupling)
        remainder = abs(error-coupling*grad)
        # M0=1/2 for this Gaussian bath, so D=2 and T=1.
        bound = 0.5*(np.expm1(2*coupling)-2*coupling)
        print(f"epsilon {coupling:.0e}  error {error:.12e}  "
              f"error/epsilon {error/coupling:.9f}  min final eigenvalue {eigen_min:.3e}"
              f"  remainder {remainder:.2e} <= {bound:.2e}")
        assert remainder <= bound and eigen_min >= -2e-10
    qutrit_check()
    length = np.pi/2
    distance_constant = (1+length)*np.sqrt(length*(4+8*length/3))+length
    lipschitz = (4*T + 8/(sigma*np.sqrt(2*np.pi)))*distance_constant
    eps = 1e-12
    # The series bound avoids cancellation in exp(x)-1-x.
    taylor_margin = 0.25*(2*eps*T)**2*np.exp(2*eps*T)
    low_grad, high_grad = bounded_quadrature()
    assert low_grad < grad < high_grad
    print(f"conservative coefficient enclosure [{low_grad:.9f}, {high_grad:.9f}]")
    upper = eps*high_grad + taylor_margin
    lower = eps*low_grad - 3*p*(eps*lipschitz/(4*p))**(4/3) - taylor_margin
    print(f"global enclosure at epsilon {eps:.0e}: [{lower:.12e}, {upper:.12e}]")
    assert 0 < lower < upper
    print("All checks passed.")


if __name__ == "__main__":
    main()
