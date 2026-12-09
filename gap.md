# Two globally optimal protocols for a dressed thermal transition

Two baths with the same temperature and the same bare transition rates require different optimal preparations, even with identical initial state, interaction algebra, maximum coupling, slew rate, and final time. In the first bath the coupling ramps up as fast as allowed. In the second it initially follows a strictly interior curve whose speed decreases during cooling. Both protocols finish with the auxiliary decoupled.

Huang and Dong derive the same scalar population equation and optimize the instantaneous cooling current over an allowed frequency interval. Their equations (1)–(3) give the reference pointwise criterion. Here the control starts and ends at the bare gap. A hard derivative bound limits the gap reachable from the initial endpoint and the gap from which the final endpoint can still be reached. Their intersection gives our envelope in (2). For the falling spectrum the interior maximizer also has to be dynamically reachable, and its intersection with the envelope sets the return arc. [Huang and Dong, equations (1)–(3)](https://arxiv.org/html/2604.21230v1)

## Hamiltonian, bath and fidelity

Use \(\hbar=1\) and inverse temperature \(\beta>0\). Let \(N=M=2\), \(Z|0\rangle=|0\rangle\), \(H_S=-x_0 Z_S/2\), \(H_A\) diagonal in \(Z_A\), and prepare \(A\) in \(|0\rangle\). The available interaction algebra is the real span of \(Z_S Z_A\):
\[
 H_{\rm int}(t)=-u(t)Z_S Z_A,\qquad
 |u|\le g,\quad |\dot u|\le s\ {\rm a.e.},\qquad u(0)=u(t_f)=0.
\]
Assume an absolutely continuous control, \(g,s,t_f>0\) and \(x_0>2g\). The physical Bohr gap in the occupied auxiliary sector is \(x=x_0+2u\), so its slew bound is \(S=2s\). The other sector has gap \(x_0-2u\). The bath acts through \(X_S\otimes I_A\). If the target starts diagonal with excited population \(p_0\), it stays diagonal and in the same auxiliary sector. For the squared fidelity to \(|0\rangle_S\), \(1-F=p(t_f)\).

The upward and downward rates are those of a thermal bosonic bath evaluated at the **dressed** gap. With normalization absorbed in its spectral density \(J\), one has \(k_\uparrow=J(x)n_\beta(x)\), \(k_\downarrow=J(x)[1+n_\beta(x)]\), \(n_\beta(x)=(e^{\beta x}-1)^{-1}\). Their sum and the equilibrium population give
\[
 q(x)=(1+e^{\beta x})^{-1},\qquad
 \Gamma(x)=J(x)\coth(\beta x/2),\qquad
 \dot p=-\Gamma(x)[p-q(x)].                                         \tag{1}
\]
This population equation even holds on the specified invariant subspace of the instantaneous nonsecular Redfield equation. The bath operator connects the two levels within each auxiliary block only. In the occupied block the opposite-frequency cross products acting on a diagonal density involve \(\sigma_\pm\rho\sigma_\pm=0\) or \(\sigma_\pm^2=0\); the frequency-matched terms produce (1) with a commuting Lamb shift. Terms connecting different auxiliary projectors also vanish. The Hamiltonian eigenbasis is fixed throughout the ramps, including when the two blocks have equal gaps. Thus no adiabatic basis-rotation term enters. The bath-memory assumption of the prescribed instantaneous weak-coupling model still applies. These are exact optima **within that dynamics and control algebra**. A joint Hamiltonian which transfers entropy to the ideal auxiliary would be an additional control resource. A larger \(N,M\) can contain this example as an invariant block if all the unused levels are initially empty and decoupled by the bath and controls.

Define the largest reachable gap with both endpoints fixed:
\[
 X(t)=x_0+\min\{2g,St,S(t_f-t)\}.                                  \tag{2}
\]
Every control has \(x(t)\le X(t)\) and \(X\) is itself admissible. For any prescribed gap path \(x(t)\) the final error is given by the single quadrature
\[
 \mathcal E[x]=p_0e^{-\int_0^{t_f}\Gamma(x(v))dv}
 +\int_0^{t_f} k_\uparrow(x(t))
             e^{-\int_t^{t_f}\Gamma(x(v))dv}\,dt .                   \tag{3}
\]

## Constant total relaxation rate

Set \(\Gamma_A(x)=\Gamma_b>0\). Then \(x_A(t)=X(t)\) minimizes (3) for every \(0\le p_0\le1\). Indeed, only \(k_\uparrow=\Gamma_b q(x)\) varies in its integral, the weight is strictly positive, and \(q\) is strictly decreasing. Thus any other continuous control that differs on a nonempty time interval is strictly worse. The minimum error is \(\mathcal E[X]\).

## An exact interior arc for a falling bath spectrum

Take \(\Gamma_B(x)=K e^{-\beta x}\) with \(K=\Gamma_b e^{\beta x_0}\). Both baths have the same rates at \(u=0\). Positive spectral densities realizing them throughout the reachable interval are \(J_j(x)=\Gamma_j(x)\tanh(\beta x/2)\). A smooth positive-frequency cutoff equal to one on a neighborhood of that compact interval can be used to give finite bandwidth. Bose occupation fixes the negative-frequency bath correlations by detailed balance. In particular this varying relaxation rate and its upward partner come from one and the same thermal spectrum in each experiment.

Write \(q_0=q(x_0)\), and choose the common initial excited population \(p_0=2q_0-q_0^2\). Assume
\[
 S\ \ge\ \frac{Kq_0}{2\beta(1-q_0)^2}.                             \tag{4}
\]
For \(t\ge0\), let \(\widehat q(t)\in(0,q_0]\) be the unique root
\[
 t=\frac{2}{K}\left[
 \frac{1}{\widehat q}+\log\widehat q-\frac{1}{q_0}-\log q_0\right],
 \qquad
 \widehat x(t)=\frac{1}{\beta}\log\frac{1-\widehat q(t)}{\widehat q(t)} .
                                                                         \tag{5}
\]
Then the global optimum with the endpoint, amplitude and slew constraints is
\[
 x_B(t)=\min\{\widehat x(t),X(t)\},\qquad
 u_B(t)=(x_B(t)-x_0)/2,\qquad
 (1-F)_{\min}=\mathcal E[x_B].                                       \tag{6}
\]
The optimum is unique in the given continuous control class. Depending on the duration and range, the interior arc meets either an upper-gap plateau or the final descending ramp.

**Derivation.** For current error \(p\), put \(r=1-\sqrt{1-p}\), so \(p=2r-r^2\). At gap \(x\) the cooling current \(C_x(p)=-\dot p\) equals \(Kq(p-q)/(1-q)\). One has the exact identity
\[
 Kr^2-C_x(p)=K\frac{(q-r)^2}{1-q}.                                  \tag{7}
\]
As a function of \(q\in(0,1)\), the current strictly increases up to \(r\) and strictly decreases after \(r\); this follows by differentiation, with derivative proportional to \(p-2q+q^2\). When the maximizing \(q=r\) is available, \(\dot p=-Kq^2\) gives (5) and
\[
 \dot{\widehat x}=\frac{K\widehat q}{2\beta(1-\widehat q)^2}.
\]
It is positive and decreasing. Condition (4) makes the entire arc feasible up to its first later meeting with \(X\). The initial rising side of \(X\) cannot cut the arc. On the flat or declining cap beyond this meeting, maximizing the current over all instantaneously allowed gaps requires using \(X\) whenever \(p\le 2q(X)-q(X)^2\). This inequality persists: at equality \(\dot p=-Kq(X)^2<0\), while \(2q(X)-q(X)^2\) is nondecreasing. All smaller accessible gaps have \(q\ge q(X)\) and yield no larger current. These observations prove that the *admissible* path (6) maximizes the current along its own solution at each instant.

For a direct global comparison, let \(p_*\) be that solution and \(p_x\) the solution for any other admissible path. At the same time and population \(p_*\), the drift difference
\(D(t)=-C_{x(t)}(p_*(t))+C_{x_B(t)}(p_*(t))\) is nonnegative. Subtraction in (1) gives
\[
 p_x(t_f)-p_*(t_f)=\int_0^{t_f}e^{-\int_t^{t_f}\Gamma_B(x(v))dv}\,D(t)\,dt .
\]
It is strictly positive for distinct continuous controls by the strict current maximum. This comparison accounts for the change in all subsequent populations caused by choosing a different gap. It does not impose a local-optimality assumption.

**An initial Gibbs state can also require the interior arc.** More generally let \(p_0\le 2q_0-q_0^2\), retaining (4). Start on the rising cap \(X\), solving (1) with that prescribed ramp until its first meeting with \(p=2q(X)-q(X)^2\); a meeting at \(t=0\) gives (5) immediately. Up to such a crossing, \(p\le 2q(X)-q(X)^2\), so the rising cap attains the largest possible current. If the rising cap crosses this threshold, continue on the interior arc (5), using the meeting time and gap as its new origins. Its slope is at most \(S\) and decreases, so it remains feasible until meeting the flat or declining cap. If there is no crossing while the cap rises, stay on the cap throughout. To see the crossing direction, at equality on the rising segment,
\[
 \frac{d}{dt}\,[2q(X)-q(X)^2-p]
     = K q(X)^2-2\beta S q(X)(1-q(X))^2 \le 0.
\]
It is strictly negative as soon as the cap has risen. On the flat or declining cap the direction is reversed. The same integral comparison proves global optimality in every case.

For an ambient Gibbs preparation \(p_0=q_0\), put \(\Delta=2g\). If \(t_f\ge2\Delta/S\) and \(q_0 e^{-\Gamma_b\Delta/S}>2q(x_0+\Delta)-q(x_0+\Delta)^2\), a crossing strictly before the upper-gap plateau is guaranteed. Indeed the uninterrupted rising-cap solution satisfies \(\dot p\ge-\Gamma_b p\). It would reach the upper gap above the threshold, having started below it. For example \(\beta x_0=\log99,\ \beta\Delta=\log4,\ \beta S/\Gamma_b=4,\ t_f\Gamma_b=4\) satisfy these inequalities. In this example the first bath maximizes the gap throughout, while the second begins on the slew limit, passes to a strictly interior arc and finally recouples to the terminal envelope. Thus the spectrum dependence also occurs when the target initially has the bath's temperature.

## Reproducible finite-temperature comparison

Measure time in \(1/\Gamma_b\) and gaps in \(1/\beta\). Set \(\beta x_0=\log99\), \(2\beta g=\log2\), \(S\beta/\Gamma_b=\log2\), \(t_f\Gamma_b=4\), \(p_0=0.0199\). The first bath reaches maximum shift at time 1, the second at \(1.986098290\); both return at maximal downward slew starting at time 3. The final excited probabilities are

| Applied control | Bath A | Bath B |
|---|---:|---:|
| \(u_A\) | **0.0070078887** | 0.0079526530 |
| \(u_B\) | 0.0070912377 | **0.0079218265** |
| \(u=0\) | 0.0101813248 | 0.0101813248 |

The coupling changes the upward/downward rate ratio by a factor two at full shift. The relaxation scale \(\Gamma_b\) can be taken weak relative to microscopic bath frequencies, scaling the physical ramp speeds and experiment duration as indicated. Choosing larger \(\beta x_0\) and the corresponding \(p_0\) also gives an arbitrarily high initial ground-state fidelity. This example treats the finite-temperature population equation exactly over a relaxation-scale preparation time; truncation to first order in the bath rate at fixed time would give a different approximation.

The script independently bounds the optimum by propagating population intervals over grid cells in gap and time. A Lipschitz path can change its gap-cell index by at most one per step when the grid spacing is \(S\Delta t\). On each such transition, bounds for the rates give the lower comparison drift \(k_\uparrow^{\min}(1-p)-k_\downarrow^{\max}p\). For the upper bound use feasible straight segments between grid nodes and the reverse rate bounds. Each transition preserves population ordering, so retaining the smallest value per cell is sufficient. The scalar propagation for constant bounds is exact apart from floating-point rounding. Separate direct integration evaluates the claimed optima and the cross-protocol errors in the table. [Verification script](verify_gap.py) · [Recorded output](gap_output.txt)

The open-problems article poses the regime where the interaction changes the transition frequencies. Lloyd and Montangero analyze information and control bandwidth. Basilewitsch et al. optimize time-dependent level splittings for a distinct superconducting reset model with a structured reservoir. The result above supplies a proved global comparison and distinct slew-limited controls in the specified commuting model. [Open-problems article](https://arxiv.org/abs/1304.0819) · [Lloyd and Montangero](https://arxiv.org/abs/1401.5047) · [Basilewitsch et al.](https://doi.org/10.1088/1367-2630/ab41ad)
