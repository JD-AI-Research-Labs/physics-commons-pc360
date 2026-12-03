# Global optimal control for the specified dressed Redfield equation

## Data and scope

Use angular frequencies throughout, so $u=H_{\rm int}/\hbar$ is a Hermitian operator on the $d=NM$ dimensional joint system. Fix the bare system and auxiliary Hamiltonians, the bath channels and correlation spectrum including any prescribed Lamb-shift convention, temperature, initial $\rho_{\rm in}=\rho_S\otimes|0\rangle\langle0|_A$, target projector $Q=|\psi\rangle\langle\psi|\otimes I_A$, and preparation deadline $\tau$. The figure of merit is the target population $F=\operatorname{Tr}(Q\rho(\tau))$ (squared fidelity to the pure target of the reduced system). The answer for the square-root fidelity follows by monotonic conversion on physical states. Specify which endpoint control values are fixed, if any, and which Hermitian controls are available. For the entire norm ball in the problem take all allowed interaction directions, or impose a given linear subspace to describe a particular device.

Let $\mathcal U$ consist of all Lipschitz controls in a compact convex control body $K\subseteq\{\|u\|\le g\}$, with $\|\dot u\|\le s$ almost everywhere and the stated endpoint conditions. Here and below the control norm is the operator norm. A Lipschitz piecewise linear pulse is implementable under these bounds. For two fixed endpoints in the same $K$ the class is nonempty exactly if their separation is at most $s\tau$, by straight-line interpolation. A fixed endpoint at an extremal separation can constrain the *entire* feasible hardware path and must not be dropped.

Denote the model by $\dot\rho=L(u)\rho=-i[H_0/\hbar+u,\rho]+\epsilon D(u)\rho$. The bath coupling parameter $\epsilon\ge0$ multiplies the Born dissipative generator (including its chosen coherent frequency shift). The initial state has trace norm one. Suppose $\|D(u)\|_{1\to1}\le d_B$ and a known modulus of continuity obeys $\|D(u)-D(v)\|_{1\to1}\le\omega_B(\|u-v\|)$, with $\omega_B(r)\to0$. The bath-correlation construction in [the generator calculation](generator.md) gives these constants without dividing by the separation of energy levels. Rediagonalizing a fully secular generator and abruptly merging equal transition frequencies defines a different optimization problem if it creates discontinuities.

## A constructive value and optimal protocols

For paths $u,v$ whose uniform separation is $\delta$, time-dependent Duhamel expansion in the Hamiltonian interaction picture gives

$$
 |J(u)-J(v)|\le E(\delta)
 :=\tau e^{\epsilon d_B\tau}\,[2\delta+\epsilon\omega_B(\delta)],
 \qquad J=1-\operatorname{Tr}(Q\rho(\tau)).
 \tag{1}
$$

Indeed the propagator between any two times has induced trace norm at most $\exp(\epsilon d_B\Delta t)$ since the Hamiltonian part is an isometry. The trace norm of the generator difference is bounded by the bracket in (1). Inserting the two propagators on either side of the difference and integrating proves the inequality even if the raw Redfield family fails positivity. Arzelà–Ascoli and the closed endpoint/slew constraints make $\mathcal U$ compact. An optimal pulse therefore exists whenever the class is nonempty.

The following finite procedure gives both upper and lower bounds on the **global** minimum and produces a feasible protocol.

1. Use $m$ equal time intervals of width $h=\tau/m$. The set of admissible nodal tuples $(X_0,\ldots,X_m)$ consists of $X_i\in K$, the endpoint constraints and $\|X_{i+1}-X_i\|\le sh$. Linear interpolation of any such tuple is admissible. Every admissible pulse is within $sh/2$ of the interpolant of its own sampled tuple: at relative time $t$ in a cell the two endpoint errors give $2sh\,t(1-t)$.
2. Cover the compact nodal domain by finitely many coordinate boxes of diameter at most $r$ in the maximum of the nodal operator norms. For **each nonempty intersection** choose a feasible tuple in that intersection, including boundary-only intersections. This preserves the hardware constraints in a class with no interior or no slew slack. In a Hermitian basis, the norm constraints are linear matrix inequalities $-shI\preceq X_{i+1}-X_i\preceq shI$ and $-gI\preceq X_i\preceq gI$. With algebraic input coefficients (including the bounds, time step, endpoint data, linear subspace and boxes), nonemptiness and a representative can be obtained by real quantifier elimination on principal minors, including singular feasible faces. A certified convex solver which checks feasibility at the boundary can be substituted. An arbitrary compact convex hardware description needs its corresponding feasibility oracle or an explicit net. Linear interpolation is nonexpansive in the nodal maximum norm. Consequently the selected *feasible* pulses cover $\mathcal U$ at radius $sh/2+r$.
3. Evolve each selected pulse under its **dressed** generator, and evaluate $J$ with a certified error at most $\xi$. For example, numerical freezing at midpoints on integration substeps of width $h'$ changes the propagated cost by at most $E(sh'/2)$. This freezing is quadrature of the actual continuous control. Each constant step has a finite matrix exponential. A power series through degree $k$ has norm remainder at most $e^z z^{k+1}/(k+1)!$ for $z=h'\|L\|$, and interval arithmetic or a product error bound can include rounding and matrix errors. Errors in the spectral input must likewise be enclosed if a numerical certificate is claimed.
4. Let $\hat J$ be the smallest of the evaluated costs and $\hat u$ its representative pulse. Then

$$
  \hat J-\xi-E(sh/2+r)\ \le\ J_*=\min_{u\in\mathcal U}J(u)
  \ \le\ J(\hat u)\ \le\ \hat J+\xi. \tag{2}
$$

Choose $h,r,\xi\to0$. Equations (1)–(2) determine the exact minimum as a limit with any requested error and give a protocol whose certified suboptimality is at most $2\xi+E(sh/2+r)$. Every convergent subsequence of these pulses as the tolerance tends to zero has an exactly optimal limit. If several pulses are equivalent, an individual sequence need not converge to one distinguished pulse. No polynomial complexity is asserted. For example even a coarse unrestricted $NM$-dimensional control graph can be very large. [A directly executable and rounded instance of this construction](discrete.md) avoids enumerating pulse histories by using monotonicity of its scalar thermal population.

For zero/free endpoints, a simple alternative in a $p$-dimensional Hilbert–Schmidt orthonormal interaction basis uses a coordinate lattice whose nearest-point error in operator norm is at most $r$. Shrink an arbitrary admissible path by $1-\eta$ before rounding its nodes, with $\eta=\max\{r/g,2r/(sh)\}<1$ for positive $g,s,h$. The rounded nodes still obey both norm and difference bounds, zero endpoints stay zero, and the feasible net radius is at most $sh/2+\eta g+r$. This argument assumes the control body is the full norm ball in that subspace. It does not impose an artificial interior requirement on the general procedure above. Zero strength gives a fixed uncoupled evolution, and zero slew allows only a constant control.

## What “good control” permits one to minimize

For a fixed pulse let $U_u(t,t')$ be its bare-plus-control unitary and let $\rho^0(t)$ be the resulting zero-noise state. Propagate the target projector back to $Q(t)=U_u(\tau,t)^\dagger Q U_u(\tau,t)$. With

$$
 J_0(u)=1-\operatorname{Tr}(Q\rho^0(\tau)),\qquad
 J_1(u)=-\int_0^\tau \operatorname{Tr}[Q(t)D(u(t))\rho^0(t)]\,dt ,
$$

the uniform bound is

$$
 |J_\epsilon(u)-J_0(u)-\epsilon J_1(u)|
 \le e^{\epsilon d_B\tau}-1-\epsilon d_B\tau. \tag{3}
$$

It follows from the norm-convergent Dyson series. Hence minimizing $J_0+\epsilon J_1$ over **all** admissible controls approximates the global value to this same error. For fixed data as $\epsilon\downarrow0$, if $\mathcal M_0=\arg\min J_0$ then

$$
 J_*(\epsilon)=\min J_0+\epsilon\min_{u\in\mathcal M_0}J_1(u)+o(\epsilon). \tag{4}
$$

For the upper bound use a minimizing member of $\mathcal M_0$. For the lower bound select minimizers of the perturbed objective and pass to a uniformly convergent subsequence. Uniform convergence to $J_0$ puts the limit in $\mathcal M_0$, and $J_1$ is continuous there. This yields the one-sided derivative in (4). In general $o(\epsilon)$ in (4) cannot be upgraded just by citing the uniform quadratic remainder in (3): near-minimizers of $J_0$ can improve $J_1$. The dressed spectrum and back-propagated target in $J_1$ show why a protocol optimized for an undressed fixed jump rate need not be optimal.

## Deadline and physical meaning

If preparation time may also be chosen in a specified compact interval, rescale to the unit time interval and add its duration as a scalar decision variable. The nodal bound is now $s\tau/m$ and the rescaled generator is $\tau L$. The finite cover above applies to the joint compact parameter space with the additional bound from varying $\tau$. With no upper deadline the free-time infimum is the decreasing limit of the values over increasing time intervals. Attainment or a convergence rate at infinite time requires an additional argument specific to the data. A qubit with positive-temperature relaxation from the excited state, zero controllable coupling and equilibrium infidelity $0<q<1$ has error $q+(1-q)e^{-\Gamma\tau}$, whose infimum $q$ is only approached. With an initially prepared target and zero allowed waiting, the free-time answer is instead exactly zero.

The catalogue gives a family of models rather than a numerical bath, initial state and protocol horizon for a unique optimum. Even after fixing these inputs, (2) certifies the chosen **equation's** minimum. If the microscopic model is known to approximate all admissible terminal populations to error $\delta_{\rm phys}$, its physical optimum differs by at most $\delta_{\rm phys}$, and the feasible numerical protocol is within $2\delta_{\rm phys}+2\xi+E$ of that optimum. The [generator analysis](generator.md) separates such a model error from control discretization and exhibits a raw Redfield example with an unphysical target population. A value above unity cannot be interpreted as physical preparation fidelity.
