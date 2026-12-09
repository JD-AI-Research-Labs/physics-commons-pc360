# A thermal swap with a globally sharp leading error

Two resonant qubits give a cooling problem in which the joint spectrum changes during an entangling pulse. For the finite deadline and endpoints specified below, optimization over every Hermitian control satisfying the two bounds gives
\[
  \min_K (1-F)=0.114170563011\ldots\,\epsilon+O(\epsilon^{4/3})
\]
in the instantaneous **nonsecular Redfield** model. Here \(F\) is the ground-state population and \(\epsilon\) multiplies the bath generator. The coefficient is an explicit integral. We give an error enclosure at finite \(\epsilon\), an asymptotically optimal control, and a conventional zero-endpoint variant for devices that control only the exchange sector. The deadline, initialization and endpoint calibrations form part of this example. [Jacobs, problem 7](https://arxiv.org/abs/1304.0819) · [Lloyd and Montangero](https://arxiv.org/abs/1401.5047)

Basilewitsch et al. established time-optimal resonant purity exchange with a two-level ancilla under their control assumptions. We use exchange to transfer entropy to a pure auxiliary. The contribution quantified here is the weak-noise leading error of that preparation in the specified dressed nonsecular generator, optimized over the endpoint-calibrated, amplitude- and slew-bounded control class below. The dissipative scalar examples in the companion analysis operate with a fixed auxiliary. [Basilewitsch et al., Fundamental Bounds on Qubit Reset](https://arxiv.org/abs/2001.09107)

## Controls and exact noiseless solution

Use frequency units \(\hbar=1\). Take \(H_0=\omega(n_S+n_A)\), \(A\) initially in \(|0\rangle\), and \(\rho_S=(1-p)|0\rangle\langle0|+p|1\rangle\langle1|\), \(0<p<1\). Write \(P_e\) for the projector on \(|00\rangle,|11\rangle\). Impose
\[
  K(0)=0,\quad K(T)=sT P_e,\quad \|\dot K\|\le s,\quad
  \|K\|\le g,\quad sT^2=2\pi,\quad g\ge sT.
\]
Every Hermitian Lipschitz path on the full four-dimensional space is admitted under these conditions. The final calibration is a parity-dependent energy shift. For a unit vector \(u\) of even parity, the endpoint difference of \(\langle u,Ku\rangle\) is \(sT\). The forward and backward Lipschitz inequalities force \(\langle u,K(t)u\rangle=st\). Since \(K(t)\le stI\), equality of this quadratic form gives \(K(t)u=st u\). Thus the even block is pinned and there are no cross-parity elements. The odd block \(K_o\) is a general Hermitian two-by-two matrix with zero endpoints and \(\|K_o(t)\|\le a(t)=s\min(t,T-t)\). Conversely any such Lipschitz odd block with \(\|\dot K_o\|\le s\) is allowed. The simultaneous even and odd slews are compatible because this is an operator-norm bound.

The specified bound is the operator norm of the calibrated Hamiltonian with a fixed energy zero. Here \(P_e=(I+Z_S Z_A)/2\); the scalar part of the final shift consumes this budget although it has no observable effect on isolated dynamics. Subtracting a time-dependent scalar changes the stated endpoint and its norm cost. Devices whose controls are only defined modulo scalar phase, or which allow only Hamiltonians with both partial traces zero, require a different endpoint argument. A construction for both conventions follows below.

Put \(\theta(t)=\int_0^t a(r)\,dr\), so \(\theta(T)=\pi/2\). The even input \(|00\rangle\) is already a coherent success, and the excited input must go from \(|10\rangle\) to \(|01\rangle\). On the odd block \(H_0=\omega I\). Any unitary transfer therefore traverses projective angle \(\pi/2\), with speed bounded by \(\|K_o\|\). Equality throughout is necessary. More explicitly, factor the scalar phase and write the odd propagator \(Y_0 I-i\mathbf Y\cdot\boldsymbol\sigma\), where \(Y=(Y_0,\mathbf Y)\) lies on the real unit three-sphere and starts at \(e_0=(1,0,0,0)\). For \(K_o=k_0 I+\mathbf h\cdot\boldsymbol\sigma\), \(|\dot Y|=|\mathbf h|\le a-|k_0|\). Perfect transfer has \(Y_0(T)=Y_z(T)=0\), hence length at least \(\pi/2\). Equality forces \(k_0=0\) a.e. and the unique shortest great-circle arc to its endpoint. All perfect controls are
\[
 K_*(t)=st P_e+
 a(t)\big(e^{i\phi}|01\rangle\langle10|+
          e^{-i\phi}|10\rangle\langle01|\big)
 \tag{1}
\]
with a constant \(\phi\). Each maps the excited component at \(T/2\) to a maximally entangled vector and stores the original target bit in the undamped auxiliary at \(T\). The mixed joint state at the midpoint is also entangled for every \(p>0\), by the negative eigenvalue of its partial transpose. The triangular cusp satisfies the Lipschitz/slew constraint, interpreted a.e.

## Thermal transverse noise and its optimized coefficient

The bath couples locally by \(X=\sigma_x^S\otimes I_A\). For the two-sided thermal rate \(S(\nu)\), set \(f(\nu)=\int_0^\infty C(u)e^{i\nu u}du\). In an instantaneous energy basis let \(B_{ij}=X_{ij} f(E_j-E_i)\). The generator is
\[
 \dot\rho=-i[H_0+K,\rho]+\epsilon([B\rho,X]+[X,\rho B^\dagger]).
\]
We retain complex one-sided coefficients and cross-frequency terms. Use the Gaussian bath
\[
 S(\nu)=e^{-(\nu-\nu_c)^2/(2\sigma^2)},\quad
 \beta=2\nu_c/\sigma^2,\quad
 C(u)=\frac{\sigma}{\sqrt{2\pi}}e^{-\sigma^2u^2/2-i\nu_c u},\quad
 f(\nu)=\tfrac12e^{-x^2}+i\,{\rm Dawson}(x)/\sqrt{\pi},\quad
 x=\frac{\nu-\nu_c}{\sqrt{2}\sigma}.
\]
It obeys \(S(-\nu)=e^{-\beta\nu}S(\nu)\). The positive-frequency oscillator spectral density in the convention of [generator.md](generator.md) is \(J(\nu)=(1-e^{-\beta\nu})S(\nu)/(2\pi)\). Both absorption and emission occur for individual bare and dressed transitions. Our data are \(T=1,\ \omega=15,\ \nu_c=7,\ \sigma=10,\ g=s=2\pi,\ p=(1+e^{\beta\omega})^{-1}\). The Gaussian correlation time \(1/\sigma=0.1\) gives \(s/\sigma^2\simeq0.063\). Quantitative errors of the frozen-bath approximation to microscopic dynamics require the separate estimates in [generator.md](generator.md).

All controls in (1) are related by an auxiliary phase commuting with the bath operator, preparation and final measurement. Set \(\phi=0\). Denote \(d(t)=st\), \(E_\pm=\omega\pm a,\ E_0=d,\ E_2=2\omega+d\). For a perfectly successful input \(|v(t)\rangle\) at time \(t\), and its backwards-propagated final failure subspace \(Q(t)\), the contribution of the dissipator to the error density is \(2{\rm Re}\langle v|X Q(t) B|v\rangle\). Terms with \(Q(t)|v(t)\rangle=0\) drop out. Here \(Q(t)\) contains \(|11\rangle\) and \(|l\rangle=\cos\theta|01\rangle-i\sin\theta|10\rangle\). The two input branches have ideal states \(|00\rangle\) and \(\cos\theta|10\rangle-i\sin\theta|01\rangle\), up to overall phase. Only \(|l\rangle\) can be reached by \(X\) from the first and only \(|11\rangle\) from the second within \(Q(t)\). Resolving the two dressed odd eigenvectors \((|10\rangle\pm|01\rangle)/\sqrt2\) gives the common coefficient
\[
\begin{split}
 b_*&=\int_0^T [(1-p)b_0(t)+p b_1(t)]\,dt,\\
 b_0&={\rm Re}\{-i\sin\theta[
  e^{i\theta} f(E_0-E_+) - e^{-i\theta} f(E_0-E_-)]\},\\
 b_1&={\rm Re}\{i\sin\theta[
  e^{-i\theta} f(E_+-E_2) - e^{i\theta} f(E_--E_2)]\}.
\end{split} \tag{2}
\]
Numerically \(b_*=0.114170563011\). Replacing all dressed transition frequencies in (2) by the bare ones at the same coherent pulse gives \(0.044460808730\). Thus the dressed dissipator changes the leading answer. The full four-dimensional ODE at \(\epsilon=10^{-3}\) gives a pulse error \(0.00011413198863\). The latter is a feasible value at that coupling.

A common alternate device imposes \(K(0)=K(T)=0\) and allows every Hermitian odd block, with zero even block and no cross-parity coupling throughout. The argument and estimates apply verbatim with \(d=0\) and \(g\ge sT/2\). It has \(b_*=0.058356365475\). Its restricted control hardware is part of this second result. Fully arbitrary controls with *both* endpoints zero could also rotate \(|00\rangle,|11\rangle\).

## Uniform global error enclosure

We quantify how close a near-perfect protocol must be to one of the swaps (1). Put \(L=\pi/2\) and change time to \(r=\theta(t)\in[0,L]\). Primes in this paragraph mean derivatives in \(r\); \(|Y'|\le1\). Write \(x=Y_0(T)^2+Y_z(T)^2\in[0,1]\). The total coherent error is \(p x\). Let \(e\) point along the transverse \((Y_x,Y_y)\) part of \(Y(T)\), choosing any transverse unit vector if that part vanishes. Set \(Y_*(r)=\cos r\,e_0+\sin r\,e\) and \(w=Y-Y_*\). Then
\[
 |w(L)|^2=2(1-\sqrt{1-x})\le2x,\qquad
 E=\int_0^L|w'|^2\,dr\le 2Y_0(T)+\int_0^L|w|^2\,dr .
\]
For the last inequality expand the square, integrate \(Y'\cdot Y_*'\) by parts and use \(Y_*''=-Y_*\). The zero-endpoint function \(v=w-(r/L)w(L)\) satisfies \(\int|v'|^2\le E\). The Dirichlet Poincaré inequality gives \(\int |w|^2\le 2(L/\pi)^2 E+2L|w(L)|^2/3\). Consequently
\[
 E\le4\sqrt{x}+(8L/3)x.
\]
Since the length to \(Y(T)\) is at least \(\arccos Y_0(T)\), one has \(0\le Y_0(T)\le\sqrt x\) and \(\int|k_0(t)|dt\le\arcsin Y_0(T)\le L\sqrt x\). The quaternion generator of a path is its velocity times its inverse. Unitary quaternion multiplication preserves norm, so its difference from the comparison generator in \(r\) is at most \(|w'|+|w|\). Integrating with \(|w(r)|\le\sqrt{L E}\) proves for the comparison swap
\[
 W=\int_0^T\|K(t)-K_*(t)\|\,dt\le C_* x^{1/4},\qquad
 C_*=(1+L)\sqrt{L(4+8L/3)}+L.
 \tag{3}
\]

Set \(M_j=\int_0^\infty u^j|C(u)|du,\ D=4M_0,\ B_*=(2DT+8M_1)C_*\), and \(R=(e^{\epsilon DT}-1-\epsilon DT)/2\). For each path write the error as \(px+\epsilon b(K)+r_K\) with \(|r_K|\le R\) by the time-ordered exponential bound and trace-zero remainder. In its first-order integral replace the coherent propagators before and after the dissipation insertion by those of the comparison swap. Duhamel's bound gives \(2DT W\) in total. Replacing the insertion itself costs at most \(8M_1W\) by the correlation integral. Thus \(|b(K)-b_*|\le B_* x^{1/4}\). Details of these trace norm estimates are also in [generator.md](generator.md). Minimizing \(p x-\epsilon B_*x^{1/4}\) over \(x\ge0\), and taking (1) as the upper-bound witness, gives
\[
 \boxed{\quad
 \epsilon b_*-3p(\epsilon B_*/(4p))^{4/3}-R
 \ \le\ \min_K(1-F)\
 \le\ \epsilon b_*+R.\quad}                                      \tag{4}
\]
An actual minimum exists since the bounded equi-Lipschitz Hermitian controls form a compact set in uniform norm and this full Redfield endpoint functional is continuous. Equation (4) makes (1) globally optimal to leading order and bounds the largest finite-noise improvement over that pulse. It does not assert exact equality of the noisy optimal control to (1). Bare nonsecular Redfield dynamics need not preserve positivity for every input and control. Here (4) encloses the *model's* optimized expectation, the simulated pulse has a positive final state in the numerical tests, and an independent microscopic prediction could have an additional error as described in [generator.md](generator.md).

For the data above \(M_0=1/2,\ M_1=(\sigma\sqrt{2\pi})^{-1}\). A conservative evaluation of (4) at \(\epsilon=10^{-12}\) gives an interval strictly inside \([9.04\times10^{-14},1.214\times10^{-13}]\), hence a strictly positive finite global minimum between these endpoints. At larger \(\epsilon\) the explicit lower bound can be loose.

## Pure interactions and an energy-zero-independent calibration

A separate construction makes the endpoint calibration and the optimizing pulse genuine bipartite interactions with both partial traces zero. Use qutrits \(S,A\); the initially occupied logical qubit has the same mixture and the auxiliary is in \(|0\rangle\). Both logical doublets have bare energies \(0,\omega\). The extra levels may, for example, have bare energies \(43,47\) respectively. The bath acts as \(X_S=|0\rangle\langle1|+|1\rangle\langle0|\), with the third level dark. This logical mixture is a specified initial preparation, thermally populated within the doublet. Designate the target \(|0\rangle_S\). In the product basis, use the diagonal operator \(D_m\) with entry \(d_{ij}\) on \(|i,j\rangle\), where
\[
  (d_{ij})=\begin{pmatrix}1&0&-1\\0&-1&1\\-1&1&0\end{pmatrix}.
\]
Impose \(K(0)=0,\ K(T)=sT D_m\), with the same \(s,T,g\). Zero row and column sums give zero partial traces. The admissible pulse \(K_*(t)=stD_m+a(t)G_\phi\), with \(G_\phi\) the exchange in (1), also has zero partial traces since its only off-diagonal entries change both local indices.

In the stated operator norm, equality of both signed endpoint slews pins all the marked \(\pm1\) basis vectors at every time. The same holds up to an irrelevant common scalar if the norm constraint instead bounds half the spectral diameter and endpoints are fixed modulo scalars. Indeed the final expectations of a positive and a negative marker differ by \(2sT\); at a.e. time the difference of the corresponding derivatives must attain \(2s\). Each marker is then a maximum or a minimum eigenvector of \(\dot K\). Subtract the time integral of the midpoint of these extremal derivatives. This selects a single representative with the two sets of marker eigenvalues \(\pm st\), \(\|\dot K\|\le s\), and \(\|K(t)\|\le st\le g\). The free block on \(|10\rangle,|01\rangle,|22\rangle\) now has zero endpoints and \(\|K_{\rm free}(t)\|\le a(t)\).

Within this block the only vector with \(S\) in its ground state is \(|01\rangle\). A coherent success must therefore traverse the projective distance \(\pi/2\) from \(|10\rangle\) in the \(H_0\) interaction picture. Projective speed is \(\Delta K_{\rm free}\le a(t)\). Equality of the integrated speeds forces a fixed shortest great-circle arc in the span of these two orthogonal states, up to the relative endpoint phase. At each interior time equality of variance and \(a^2\) forces \(\langle K_{\rm free}\rangle=0\) and \(K_{\rm free}^2|\psi\rangle=a^2|\psi\rangle\) on the evolving branch. Its Schrödinger derivative fixes \(K_{\rm free}|\psi\rangle\) along the orthogonal tangent, and the squared identity fixes its action on that tangent. This decouples \(|22\rangle\) and gives precisely \(aG_\phi\) on the logical odd pair, in both pictures because its two bare energies coincide. The scalar action on \(|22\rangle\) is irrelevant to (2).

The ideal logical sector remains closed for the bath insertion. Its four energies in (2) are now \(E_0=st,\ E_2=2\omega-st,\ E_\pm=\omega\pm a\), giving \(b_{\rm int}=0.124869116592\ldots\). Independent integration of the full nine-dimensional tangent equation agrees to \(1.5\times10^{-15}\). Every perfect control has this coefficient, so the optimized error is \(\epsilon b_{\rm int}+o(\epsilon)\). Indeed the first-order expansion is uniform, the coefficient continuous, and any convergent subsequence of optimizers as \(\epsilon\downarrow0\) has a coherently perfect limit. Compare with the feasible ideal pulse for the matching upper bound. In the phase-quotient convention apply compactness to the pinned representatives. Restriction to controls with both partial traces zero preserves the lower bound and the feasible optimizer. The explicit \(\epsilon^{4/3}\) estimate (4) was proved for the two-qubit model.

## Numerical reproduction

Run **python3 verify_transfer.py** with NumPy and SciPy installed. The local run used **python3 -I verify_transfer.py**. [Recorded output](transfer_output.txt) compares (2) to differentiation of the full Redfield ODE in an independently diagonalized basis and to finite-coupling RK integration. For a conservative enclosure on \(b_*\) the checker also evaluates a 256-point composite midpoint sum. Its error is at most \(T^2(2\max a+4sM_1)/(4\cdot256)\), since \(|f|\le1/2,\ |f'|\le M_1\) and each dressed frequency has slope at most \(2s\). The integrand is continuous at the cusp and piecewise has this derivative bound. Arithmetic uses 60-digit decimals with an additional \(10^{-12}\) allowance. In this calculation \(|\theta|\le\pi/2,\ |x_{\rm Dawson}|^2<6\). The 36-term sine/cosine remainders are bounded by \(1.58^{72}/72!\) for cosine and \(1.58^{73}/73!\) for sine. In the Dawson representation \(xe^{-x^2}\sum_{m\ge0}x^{2m}/(m!(2m+1))\), the omitted absolute tail after \(m=60\) is bounded by \(2.5(6^{61}/61!)/(1-6/62)<10^{-32}\). The positive-series intermediate sums stay below \(e^6\); recurrence roundoff per term at 60 digits accumulates with amplification at most \(e^6\), well inside the arithmetic allowance. The resulting enclosure \(0.10705<b_*<0.12129\) suffices for the stated finite lower bound; the more precise digits above come from adaptive quadrature and the independent ODE.
