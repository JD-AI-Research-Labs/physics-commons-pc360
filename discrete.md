# Certified preparation with two peaks in the thermal spectrum

This example gives a fully reproducible nonmonotone spectrum for which one can bound the global optimum over **all** continuous-time pulses in the stated hardware class. The lower bound allows waveforms between all grid points. The upper bound comes from a specific feasible continuous pulse whose complete node list the program can print.

The scalar current criterion of Huang and Dong is a useful comparison when the frequency can be chosen pointwise. Here the feasible state for the optimization includes the current gap. The hard bound on its time derivative restricts each admissible graph edge to a change of zero or one spatial step per time step. Fixing both endpoint nodes at zero enforces the return to the bare gap. The interval sweep below includes the off-grid values that such continuous pulses can visit between adjacent nodes. [Huang and Dong, equations (1)–(3)](https://arxiv.org/html/2604.21230v1)

## Physical input

Work in units $\hbar=\beta=1$ with $Z|0\rangle=|0\rangle$. A pure auxiliary in $|0\rangle$ and the interaction $-(u/2)Z_S Z_A$ give the target qubit an instantaneous energy gap $w=5+u$. The bath couples to $X_S$. Fix $|u|\le1$, $|\dot u|\le1$, $u(0)=u(12)=0$, so the interaction bounds are $g=s=1/2$ in these units. The initial excitation is $p(0)=7/200$. On this invariant diagonal initial sector the full instantaneous Bloch–Redfield population equation agrees with the thermal population equation. The target infidelity is $p$, and

$$
 \dot p=\Gamma(u)[q(u)-p],\quad q(u)=(1+e^{5+u})^{-1},\qquad
 \Gamma(u)=0.02+\frac{0.35}{1+[(u+0.40)/0.22]^2}
                   +\frac{0.15}{1+[(u-0.65)/0.25]^2}.
$$

The upward and downward rates are $\Gamma q$ and $\Gamma(1-q)$. Their ratio $e^{-w}$ is detailed balance at the specified temperature. The two positive spectral peaks compete with the lower equilibrium excitation of a larger gap. These rates can be implemented as a positive bath spectral density on the sampled interval; its smooth continuation elsewhere does not enter the populations here. This is a calculation of the prescribed instantaneous equation. A microscopic finite-memory error at a chosen ramp speed is separate. If smaller slew and slower relaxation relative to bath memory are desired, time-dilate the model by a common factor $K$: replace the deadline by $12K$, $\Gamma$ and the maximum $|\dot u|$ by $1/K$ times their displayed values and use $u(t/K)$. The population path is then unchanged as a function of rescaled time.

## A certificate without a local-minimum assumption

Use $h=1/m$ for both the time and gap-shift grid. Round an arbitrary admissible pulse at each time node to the nearest spatial node, using a fixed translation-invariant tie rule. Consecutive rounded values differ by at most one step because the original increment is at most $h$. Both endpoints are exactly zero. Throughout an interval with rounded endpoints $ih,jh$, the true control is within $h$ of their midpoint: the mean of its distances to the two unrounded endpoints is at most $h/2$, and the nodal rounding contributes at most $h/2$ more. Conversely linear interpolation between any admissible rounded nodes is physically achievable and lies between its two endpoints.

For a fixed constant rate $\gamma$ and equilibrium $q$ the scalar time step is the increasing affine map $p\mapsto e^{-\gamma h}p+(1-e^{-\gamma h})q$. For each edge compute independent lower and upper rates $\gamma_l,\gamma_h$ over the entire allowed spatial interval by minimizing or maximizing each Lorentzian using its extreme distances from the peak. Bound $q$ by evaluating the endpoints, since it is monotone. The **lower** transition over any variable pulse in this interval is bounded by the minimum of the two affine steps at $q_l$ and $\gamma=\gamma_l,\gamma_h$. The comparison ODE has derivative $\min_{\gamma\in[\gamma_l,\gamma_h]}\gamma(q_l-p)$. Its solutions stay on their starting side of $q_l$, so precisely one of the two constant-rate steps minimizes the terminal value. The upper transition analog uses the maximum at $q_h$.

Propagate the smallest lower enclosure at each possible end node through the resulting graph; every continuous control has a path in that graph. Independently optimize the midpoint affine maps and save their minimizing predecessor nodes to construct a candidate. Re-evolve its actual **linear** pulse from its initial state using upper transitions on the narrower interval between its known endpoints. This upper enclosure is feasible. The lower program may combine rate and equilibrium extremes which are never physically simultaneous; relaxing them can only decrease the lower bound. Refinement shrinks all these intervals and converges by uniform continuity of the rates and scalar comparison. The graph uses a number of elementary transitions quadratic in $m$ for fixed horizon. The general noncommuting matrix problem has no such scalar monotonicity reduction.

All spectral rate bounds in the program are exact rational functions. Positive exponentials are enclosed by rounding the input in both directions, applying Python Decimal's correctly rounded exponential and stepping to the adjacent outer values. Subsequent coefficients use directed decimal rounding. The affine propagation is done by exact integers on a $10^{-13}$ probability lattice, rounding lower bounds down and upper bounds up at every step. The reported outer bracket also rounds outward. The analytical convergence statement permits increasing the decimal precision and lattice scale as the time grid is refined.

## Result and waveform

At $m=216$ the minimum excitation over all admissible continuous pulses is in **$[0.0066171,\,0.0066799]$**. The calculated pulse first brings the gap near the faster peak at negative $u$. It then crosses to the positive peak, where the colder equilibrium becomes advantageous, before switching off. The midpoint-grid estimate is $0.0066647807$. Its separation from the physical optimum is controlled by the enclosing interval. The result is a numerical interval for this particular spectrum. [Analytical protocols for other spectra](gap.md).

Run the following command at the project root to print all 2,593 nodes of the continuous, piecewise-linear witness. Both integer columns are divided by 216. The first is time, the second is $u$. Connecting neighboring nodes by straight lines reproduces the pulse.

~~~sh
python3 -I verify_discrete.py --pulse
~~~

The normal verification command without the flag prints the certified brackets and 13 representative waveform samples. [Solver](verify_discrete.py) · [Recorded output](discrete_output.txt).
