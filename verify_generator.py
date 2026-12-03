"""Numerical checks of PC-360/generator.md, using the Python standard library."""

import cmath
import math


GAUSS = math.log(4) / 4
SIGMA_X = (0, 1, 1, 0)
HAMILTONIAN = (0, 0, 0, 1)


def correl(t):
    return cmath.exp(-t*t/(4*GAUSS) - 1j*t) / (2 * math.sqrt(math.pi*GAUSS))


def integrate(function, end, steps):
    step = end / steps
    weighted = function(0) + function(end)
    weighted += sum((4 if k % 2 else 2) * function(k*step) for k in range(1, steps))
    return weighted * step / 3


def half_transform(freq):
    return integrate(lambda t: correl(t)*cmath.exp(1j*freq*t), 10, 4000)


def product(a, b):
    return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2)) for i in range(2) for j in range(2))


def comm(a, b):
    return tuple(p-q for p, q in zip(product(a,b), product(b,a)))


def shift(x, k, step):
    return tuple(a+step*b for a, b in zip(x, k))


def projection(vec):
    return tuple(a*b.conjugate() for a in vec for b in vec)


def expect(x, vec):
    return sum(vec[i].conjugate()*x[2*i+j]*vec[j] for i in range(2) for j in range(2))


def evolve(state, derivative, horizon):
    step = horizon / 40
    for _ in range(40):
        k1 = derivative(state)
        k2 = derivative(shift(state, k1, step/2))
        k3 = derivative(shift(state, k2, step/2))
        k4 = derivative(shift(state, k3, step))
        state = tuple(x+step*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(state,k1,k2,k3,k4))
    return state


def main():
    down, up = half_transform(1), half_transform(-1)
    assert abs(2*down.real - 1) < 1e-12 and abs(2*up.real-0.25) < 1e-12
    b = (0, down, up, 0)
    bh = (0, up.conjugate(), down.conjugate(), 0)
    c, s = math.sqrt(2/3), math.sqrt(1/3)
    psi, phi = (c,s), (-s,c)
    pure = projection(psi)

    def redfield(x):
        return tuple(v+w for v,w in zip(comm(product(b,x), SIGMA_X), comm(SIGMA_X, product(x,bh))))

    slope = expect(redfield(pure), phi)
    assert abs(slope + 1/18) < 1e-12
    first_moment = math.sqrt(GAUSS/math.pi)
    print(f"Gamma(+1)={down:.9g}, Gamma(-1)={up:.9g}, orthogonal population slope {slope.real:.9f}")
    print(f"memory time M1/M0={2*first_moment:.8f}, horizon T=0.01")
    # Test the modulus of B_H at the exact crossing of a diagonal qubit Hamiltonian.
    for gap in [1, 0.1, 0.01, 0.001]:
        # H=diag(-gap/2,gap/2), K=0, so 2||H-K||=gap.
        difference = max(abs(half_transform(w)-half_transform(0)) for w in [gap, -gap])
        assert difference <= first_moment * gap * (1+1e-12)
    print("four collision/crossing checks obey the M1 bound")

    horizon = 0.01
    phi_out = (phi[0], cmath.exp(-1j*horizon)*phi[1])
    for eps in [0.1, 0.03, 0.003]:
        eta = eps*horizon/100
        initial = tuple((1-eta)*x + (eta/2 if i in (0,3) else 0) for i,x in enumerate(pure))

        def rhs(x):
            return tuple(-1j*v+eps*w for v,w in zip(comm(HAMILTONIAN,x),redfield(x)))

        final = evolve(initial, rhs, horizon)
        pop = expect(final, phi_out)
        bound = eps*horizon*(-1/18 + 2*horizon + (2*eps*horizon + 0.01)*math.exp(2*eps*horizon))
        assert abs(final[0]+final[3]-1) < 1e-14 and abs(pop.imag) < 1e-15
        assert pop.real < bound < -0.023*eps*horizon
        print(f"eps={eps:g}, initial min eigenvalue {eta/2:.2g}, 1-F={pop.real:.8g}, analytic upper bound {bound:.8g}")
        if eps == 0.1:
            slip_integral = (first_moment * -math.expm1(-horizon**2/(4*GAUSS)) +
                             horizon/2 * math.erfc(horizon/(2*math.sqrt(GAUSS))))
            microscopic_arg = 2*eps*correl(0).real*horizon**2
            frozen_arg = 2*eps*horizon
            error = (math.expm1(microscopic_arg)-microscopic_arg +
                     math.expm1(frozen_arg)-frozen_arg + 4*eps*slip_integral)/2
            assert error > -pop.real
            print(f"  conservative microscopic fidelity error allowance {error:.8g}")
    # The exact microscopic second-order leakage of the pure input is a positive
    # quadratic form. Integrate the double-time kernel on independent midpoints.
    n = 130
    times = [(i+.5)*horizon/n for i in range(n)]
    amp = [c*c*cmath.exp(1j*t) - s*s*cmath.exp(-1j*t) for t in times]
    microscopic = sum(amp[i] * amp[j].conjugate() * correl(y-x)
                      for i,x in enumerate(times) for j,y in enumerate(times)) * (horizon/n)**2
    assert abs(microscopic.imag) < 1e-15 and microscopic.real > 0

    def window(freq):
        x = horizon * freq / 2
        return horizon * cmath.exp(1j*x) * (math.sin(x)/x if x else 1)

    def spectral_integrand(w):
        freq = w - 14
        spectrum = math.exp(-GAUSS*(freq-1)**2)
        amplitude = c*c*window(freq+1) - s*s*window(freq-1)
        return spectrum * abs(amplitude)**2 / (2*math.pi)

    spectral = integrate(spectral_integrand, 30, 5000)
    assert abs(microscopic.real - spectral) < 1e-12
    print(f"pure-input microscopic order-eps leakage, time kernel {microscopic.real:.9g}, frequency overlap {spectral:.9g}")


if __name__ == "__main__":
    main()
