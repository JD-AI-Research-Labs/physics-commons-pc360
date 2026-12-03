# Regularity, weak noise and physical error of instantaneous Redfield control

## What the sources ask

Kurt Jacobs, §II.3, Problem 7, asks for optimal preparation with a norm and a rate bound on the interaction. The preceding paragraphs explain the distinction between fixed bath dynamics and an interaction that moves energy levels. They motivate using the Redfield coefficients of the instantaneous joint Hamiltonian. This is a physical modeling assumption. Lloyd and Montangero study control parametrization, bandwidth, finite-precision reachability and noise in a control field. Their bounds do not supply a solution of the dressed thermal optimization. [Jacobs, Problem 7](https://arxiv.org/html/1304.0819v3) · [Lloyd and Montangero](https://arxiv.org/html/1401.5047v1)

## Gap-independent constants for the full nonsecular generator

Write energies in angular-frequency units (\(\hbar=1\)). Take one Hermitian coupling \(A=A_S\otimes I_A\) to a centered Hermitian bath field \(B\), with interaction \(\lambda A\otimes B\), \(\epsilon=\lambda^2\), \(a_0=\|A\|\), \(C(u)=\langle B(u)B(0)\rangle\). Use \(C(-u)=\overline{C(u)}\). The two-sided spectral rate \(S(\nu)=\int_{\mathbb R}e^{i\nu u}C(u)\,du\) is nonnegative, and an equilibrium bath has \(S(-\nu)=e^{-\beta\nu}S(\nu)\). In an oscillator convention with \(J\) excluding the Bose factor, \(S(\nu)=2\pi J(\nu)/(1-e^{-\beta\nu})\) for \(\nu>0\). Other normalizations of \(J\) require corresponding rate conversion. The half transform \(\Gamma(\nu)=\int_0^\infty C(u)e^{i\nu u}du\) includes its imaginary, dispersive part. That part generally requires the spectrum over the full frequency axis or a specified renormalization.

For joint Hamiltonian \(H\) define

\[
 B_H=\int_0^\infty C(u)e^{-iuH}A e^{iuH}\,du,\qquad
 {\cal R}_H(X)=[B_H X,A]+[A,X B_H^\dagger],\qquad
 {\cal L}_H X=-i[H,X]+\epsilon{\cal R}_H(X).                     \tag{1}
\]

Here \(B_H\) is a system operator. Equation (1) retains all cross-frequency terms and the Lamb-shift terms. In an energy basis \( (B_H)_{mn}=A_{mn}\Gamma(E_n-E_m)\), which also proves invariance under changes of basis within degenerate eigenspaces. For \(M_k=\int_0^\infty u^k|C(u)|du\), assume first \(M_0<\infty\). Define the induced trace norm on superoperators and \(D=4a_0^2M_0\). Commutator and unitary Duhamel bounds give, with \(\delta=\|H-K\|\),

\[
 \|{\cal R}_H\|_{1\to1}\le D,\qquad
 \|{\cal R}_H-{\cal R}_K\|_{1\to1}\le
  4a_0^2\int_0^\infty |C(u)|\min(2,2u\delta)\,du.               \tag{2}
\]

Indeed the conjugated \(A\)'s differ in norm by at most \(a_0\min(2,2u\delta)\). Dominated convergence gives a uniform modulus. With \(M_1<\infty\) the second bound is at most \(8a_0^2M_1\delta\). For two controlled paths from the same input of norm one, the final trace-norm difference is at most
\[
 e^{\epsilon DT}\int_0^T
 \big[2\|H(t)-K(t)\|+\epsilon\|{\cal R}_{H(t)}-{\cal R}_{K(t)}\|_{1\to1}\big]\,dt.
\]
This uses a two-propagator Duhamel comparison and the unitary interaction picture, for which the Redfield propagator over an interval of length \(u\) has norm at most \(e^{\epsilon Du}\).

If only a continuous effective \(\Gamma\) on the compact accessible Bohr interval is specified, finite dimension still gives continuity without individually tracking spectral projectors. For \(X=-\operatorname{ad}_H,Y=-\operatorname{ad}_K\), self-adjoint on the Hilbert–Schmidt operator space, \(B_H=\Gamma(X)A\). With spectral projections \(P_x,Q_y\), use \(\Gamma(X)-\Gamma(Y)=\sum_{x,y}(\Gamma(x)-\Gamma(y))P_xQ_y\) and \((x-y)P_xQ_y=P_x(X-Y)Q_y\). If the joint Hilbert dimension is \(d\) and \(\omega_\Gamma(r)\) is a uniform modulus, the Hilbert–Schmidt induced operator-norm bound is
\[
 d^4 \sup_{0<r\le {\rm diam}}\omega_\Gamma(r)\min(1,2\delta/r).
\]
It tends to zero by splitting small and large \(r\). Multiply by \(\|A\|_{\rm HS}\) to bound \(B_H-B_K\). A dimensionless factor such as \(d^4\) is unnecessary under (2). KMS alone supplies neither a continuity modulus nor a controlled half transform. Full secularization, which discards terms according to exact Bohr-frequency equalities, has different behavior at a crossing.

## Two distinguishable error estimates

Let \(\mathcal U(t,0)\) be the coherent evolution superoperator for the chosen control, and \(R_I(t)=\mathcal U(t,0)^{-1}{\cal R}_{H(t)}\mathcal U(t,0)\). Put \(r(x)=e^x-1-x\). Within the stipulated instantaneous Redfield ODE, for every admissible control at the common deadline \(T\),

\[
 \left\|\rho_I(T)-\rho_0-\epsilon\int_0^T R_I(t)\rho_0\,dt\right\|_1
 \le r(\epsilon DT).
 \tag{3}
\]

This follows by bounding the time-ordered exponential series. An expectation of any effect has error at most this bound, or half of it for Hermitian trace-zero residuals. Supremum over controls preserves an additive uniform error bound. This certifies the weak-noise expansion of the model on the specified horizon.

An additional *microscopic* certificate is available under explicit stronger assumptions. Take a centered Gaussian free bosonic bath, linear field coupling, factorized thermal initialization, finite \(C(0)\), and a well-defined interaction-picture dynamics. Suppose \(\|\dot H\|\le s\). Let \(\Phi_{\rm mic}\) denote its exact reduced channel and \(\Phi_{\rm fr}\) the frozen Redfield propagator on \([0,T]\). Uniformly for density operators and controls in this class,

\[
\begin{split}
 \|(\Phi_{\rm mic}-\Phi_{\rm fr})(\rho_0)\|_1
 \le{}&r(2\epsilon a_0^2 C(0)T^2)+r(\epsilon DT)\\
 &+4\epsilon a_0^2\left[
 \int_0^\infty\min(T,u)|C(u)|\,du
 +\int_0^T(T-u)|C(u)|\min(2,su^2)\,du\right].                  \tag{4}
\end{split}
\]

To prove the first remainder, expand the exact reduced state in nested interaction-picture commutators. At order \(2m\) there are \(2^{2m}\) left/right operator products and \((2m-1)!!\) Wick pairings of the bath fields. The latter have absolute correlators at most \(C(0)\) by stationarity and Cauchy–Schwarz. Time ordering supplies \(T^{2m}/(2m)!\). Thus the order-\(2m\) term has trace norm at most \([2\epsilon a_0^2 C(0)T^2]^m/m!\); odd moments vanish. For the standard Fock thermal purification, each field on particle sectors up to \(j\) has norm there at most \(2\sqrt{C(0)}\sqrt{j+1}\). The vacuum-vector Dyson series hence converges by comparison to \(\sum_m(2|\lambda|a_0\sqrt{C(0)}T)^m/\sqrt{m!}\), justifying expansion under the reduced trace. Equation (3) bounds the other remainder.

At second order the exact term uses \(B_t=\int_0^t C(u)\,U(t,t-u)A U(t,t-u)^\dagger du\) in the two commutators, conjugated to the interaction picture and acting on \(\rho_0\). Extending the upper limit to infinity with frozen \(H(t)\) gives the first integral in the square brackets of (4), a preparation or initial-slip error. On the retained interval the two unitaries differ by at most \(\int_{t-u}^t\|H(q)-H(t)\|dq\le su^2/2\). Conjugation of \(A\) gives the second integral. When \(M_1,M_2\) are finite the two integrals are at most \(M_1\) and \(sTM_2\), respectively.

These are conservative finite-horizon estimates and can be loose on relaxation times. At fixed \(T\) the first two remainders in (4) are \(O(\epsilon^2)\); the bracket need not be. Half of (4) is a uniform additive error bar on any one effect expectation and its separately optimized value. A non-Gaussian bath requires higher-correlation information to justify the first remainder, and a correlated or slipped initial state changes the initial-boundary term. For rigorous Redfield and coarse-graining error analyses in complementary regimes see [Mozgunov and Lidar](https://doi.org/10.22331/q-2020-02-06-227).

## A physical first-order limit on perfect preparation at a fixed deadline

Under the microscopic hypotheses above, consider a fixed \(T>0\), initial joint density operator \(\rho_0\), coherent joint propagator \(U(t)\), and target projector \(P=|g\rangle\langle g|\otimes I_A\). For a coherently perfect preparation, put \(Q=U(T)^\dagger (I-P)U(T)\). Thus \(Q\rho_0^{1/2}=0\). The leading exact microscopic infidelity is \(\epsilon J_2+O(\epsilon^2)\), with

\[
 K(t)=Q U(t)^\dagger A U(t)\rho_0^{1/2},\qquad
 J_2=\int_{\mathbb R}{d\nu\over 2\pi}\, S(\nu)
           \left\|\int_0^T e^{i\nu t}K(t)\,dt\right\|_{\rm HS}^2.       \tag{4a}
\]

In the ket/bra Dyson expansion, the terms with two interactions on one side vanish against \(Q\), because the opposite side has \(Q\rho_0^{1/2}=0\). The term with one interaction on each side has scalar kernel \(C(t'-t)\) multiplying \({\rm Tr}\,K(t')^\dagger K(t)\). Fourier transformation proves (4a). Spectral-overlap calculations for controlled weak-coupling decay have a long history. [Kofman and Kurizki](https://arxiv.org/abs/quant-ph/0107076) · [Gordon, Kurizki and Kofman](https://arxiv.org/abs/quant-ph/0608175)

If \(S\) is positive almost everywhere on any nonempty open frequency interval, then \(J_2=0\) holds exactly when \(K(t)=0\) for the entire path. Indeed each entry of the transform of \(K\) on the finite interval is entire. Vanishing almost everywhere on an interval implies vanishing identically. Fourier uniqueness and continuity recover \(K(t)=0\) everywhere. At the endpoint the coherent joint state is \(|g\rangle\langle g|\otimes\sigma_A\), so for \(A=A_S\otimes I_A\),

\[
 \|K(T)\|_{\rm HS}^2=d_g^2
  :=\langle g|A_S^2|g\rangle-|\langle g|A_S|g\rangle|^2 .
\]

Thus a target with \(d_g>0\) suffers strictly positive leading microscopic leakage on every coherently perfect path. For a uniform bound, let \(\mathcal K\) be a compact class of admissible Hamiltonian paths in the uniform topology with at least one coherently perfect path. Finite-dimensional closed amplitude and slew restrictions on a fixed time interval give such compactness. Put \(p_0\) for the coherent infidelity. The minimizing value over **all** paths in \(\mathcal K\), including controls that depend on \(\epsilon\), obeys

\[
 \min_{\mathcal K}p_{\rm mic}(\epsilon)
    =\epsilon \min_{\{u\in\mathcal K:p_0(u)=0\}} J_2(u)+o(\epsilon).
                                                               \tag{4b}
\]

For general paths the coefficient of \(\epsilon\) is the double-time Dyson coefficient before using the perfect-preparation cancellation. It is continuous in the path by unitary Duhamel and dominated convergence, and the Wick bound above controls the remainder uniformly. A perfect minimizing path gives the upper estimate. Any sequence of asymptotically minimizing paths with errors \(o(\epsilon)\) has cluster points with \(p_0=0\) by this upper estimate and boundedness of the coefficient. Since \(p_0\ge0\), taking the lower limit along such subsequences gives (4b). Compactness and (4a) make the coefficient in (4b) strictly positive when \(d_g>0\) and \(S\) has the interval property.

A conservative numerical lower bound follows if \(S\) has a known positive floor on a sufficiently large two-sided frequency band. Put \(L=2a_0\sup_{u,t}\|H_u(t)\|\), \(\tau=\min(T,d_g/(2L))\) for \(L>0\), and \(\tau=T\) for \(L=0\). Since \(\|\dot K\|_{\rm HS}\le L\), one has \(\|K(t)\|_{\rm HS}\ge d_g/2\) during the last \(\tau\). Parseval bounds the total spectral integral of the squared transform from below by \(d_g^2\tau/4\) with measure \(d\nu/(2\pi)\). Integration by parts bounds the tail outside \([-W,W]\) from above by \((2a_0+LT)^2/(\pi W)\), since \(\|K(t)\|_{\rm HS}\le a_0\). Consequently,

\[
 W\ge {8(2a_0+LT)^2\over \pi d_g^2\tau}
 \quad\Longrightarrow\quad
 J_2\ge {d_g^2\tau\over8}\underset{|\nu|\le W}{\operatorname{ess\,inf}}S(\nu).
\]

The strict conclusion uses a fixed Hamiltonian budget and deadline. Different limiting families of horizons, system dimensions, baths or control budgets require separate estimates. For \(d_g=0\), (4a) still tests the complete path.

## Why bare Redfield can report fidelity greater than one

For distinct Bohr components \(A_\omega\) of one Hermitian coupling, the dissipative coefficient matrix in (1), after isolating its Hamiltonian commutator, has entries \(\Gamma(\omega)+\Gamma(\omega')^*\) in a consistent index convention. Each pair has principal minor \(-|\Gamma(\omega)-\Gamma(\omega')|^2\). Distinct nonzero traceless Bohr components are Hilbert–Schmidt orthogonal, so a negative minor on two such components obstructs a Lindblad generator. Non-complete-positivity alone would not ensure a negative population on an unentangled state. The following explicit example gives the stronger failure.

Let \(H=|1\rangle\langle1|,\ A=\sigma_x\) and choose \(a=\log 4/4\). The Gaussian spectrum

\[
 S(\nu)=e^{-a(\nu-1)^2},\qquad
 C(u)=\frac{e^{-u^2/(4a)}e^{-iu}}{2\sqrt{\pi a}}
\]

is positive and satisfies KMS with \(\beta=\log4\), \(S(1)=1,\ S(-1)=1/4\). Its bosonic spectral density on positive frequencies is \(J(\nu)=(1-e^{-\beta\nu})S(\nu)/(2\pi)\). All correlation moments exist, \(M_0=1/2,\ M_1=\sqrt{a/\pi}\). Take orthogonal states

\[
 |\psi\rangle=\sqrt{2/3}|0\rangle+\sqrt{1/3}|1\rangle,\qquad
 |\phi\rangle=-\sqrt{1/3}|0\rangle+\sqrt{2/3}|1\rangle .
\]

For the pure preparation, the initial dissipative slope of the orthogonal population is
\[
 \langle\phi|{\cal R}_H(|\psi\rangle\langle\psi|)|\phi\rangle
 =2(1/3)\operatorname{Re}\big[-\Gamma(1)/3+2\Gamma(-1)/3\big]
 =-1/18 .
\]
Both Lamb shifts are retained. The imaginary parts drop out of this real matrix element.

Here is a strict, full-rank-input witness at a fixed deadline. Set \(T=1/100,\ 0<\epsilon\le1/10\), \(\eta=\epsilon T/100\), and \(\rho_0=(1-\eta)|\psi\rangle\langle\psi|+\eta I/2\). Predeclare the target \(e^{-iHT}|\psi\rangle\). The Schrödinger-picture comparator projector is its orthogonal complement at time \(T\). In the interaction picture \(\|R_I(t)-R_I(0)\|_{1\to1}\le4t\), because \(D=2\) and the norm of the Hamiltonian commutator is at most 1 after subtracting \(I/2\). For the pure input the first-order complementary population is at most \(-\epsilon T/18+2\epsilon T^2\). Replacing it by the full-rank input changes the final answer by at most \(\eta e^{2\epsilon T}\), and (3) adds \(r(2\epsilon T)\le2\epsilon^2T^2 e^{2\epsilon T}\). Therefore

\[
 1-F_{\rm fr}
 \le \epsilon T[-1/18+2T+2\epsilon T e^{2\epsilon T}
                        +e^{2\epsilon T}/100]
 <-0.023\,\epsilon T .
 \tag{5}
\]

Constant control has zero slew. If a designated *bare ground state* is desired, take \(H_S\) with ground vector \(e^{-iHT}|\psi\rangle\), \(H_A=0\), and the static interaction \((H-H_S)\otimes Z_A\) with the ideal auxiliary initialized in the \(+1\) eigenstate. The sampled sector has Hamiltonian \(H\) and remains invariant under both coherent and bath dynamics. Choose the stated amplitude allowance at least \(\|H-H_S\|\). The initial state of the target system is full rank, and the auxiliary is pure.

For this example the correlation-time convention \(M_1/M_0=2\sqrt{a/\pi}\simeq0.664\) exceeds the observation time by about a factor of 66. Although the frozen Hamiltonian is exact, extending the memory integral to infinity immediately after a factorized preparation is inaccurate on this interval. At first microscopic order in \(\epsilon\), the complementary population created from the pure input is a positive quadratic form of the finite-time bath correlation. Equation (4) allows an error larger than (5). The certificate (5) concerns the **raw Redfield optimization**. A physical state has fidelity at most one; clipping the result cannot certify a physical minimum at the order of the clipped error. Initial slip and domain restrictions for Redfield states have a substantial history. [Gaspard and Nagaoka](https://doi.org/10.1063/1.479867)

The [verification script](verify_generator.py) integrates the complex half transforms, tests their crossing modulus, propagates three strictly positive qubit inputs, and checks the sign of the microscopic second-order population by independent bath-correlation quadrature. Run it from the repository directory with Python and the `-IB` options. [Recorded results](generator_output.txt)
