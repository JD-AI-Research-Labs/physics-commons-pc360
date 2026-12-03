"""Outward-rounded pulse optimization for a two-peak dressed KMS spectrum."""

from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction as F
from math import ceil
import sys


getcontext().prec = 50
SCALE = 10**13
DEADLINE = 12
INITIAL = F(7,200)
PEAKS = ((F(7,20),F(-2,5),F(11,50)), (F(3,20),F(13,20),F(1,4)))


def rate(u):
    return F(1,50) + sum(amp/(1+((u-center)/width)**2)
                          for amp,center,width in PEAKS)


def rounded_exp(x):
    """Bounds for exp of an exact rational, via directed decimal rounding."""
    ctx=getcontext()
    ctx.rounding=ROUND_FLOOR
    lo=D(x.numerator)/D(x.denominator)
    ctx.rounding=ROUND_CEILING
    hi=D(x.numerator)/D(x.denominator)
    # Decimal.exp is correctly rounded to nearest, independent of context mode.
    return lo.exp().next_minus(), hi.exp().next_plus()


def coefficients(gamma, u, resolution):
    alo,ahi=rounded_exp(-gamma/resolution)
    elo,ehi=rounded_exp(5+u)
    ctx=getcontext()
    ctx.rounding=ROUND_CEILING
    den_hi=1+ehi
    ctx.rounding=ROUND_FLOOR
    den_lo=1+elo
    qlo=D(1)/den_hi
    clo=(1-ahi)*qlo
    a0=int((alo*SCALE).to_integral_value(rounding=ROUND_FLOOR))
    c0=int((clo*SCALE).to_integral_value(rounding=ROUND_FLOOR))
    ctx.rounding=ROUND_CEILING
    qhi=D(1)/den_lo
    chi=(1-alo)*qhi
    a1=int((ahi*SCALE).to_integral_value(rounding=ROUND_CEILING))
    c1=int((chi*SCALE).to_integral_value(rounding=ROUND_CEILING))
    return a0,c0,a1,c1


def band(half_index,radius,resolution):
    """Interval of gaps and rates, with radius in half-grid units."""
    lo=max(F(-1),F(half_index-radius,2*resolution))
    hi=min(F(1),F(half_index+radius,2*resolution))
    slow=fast=F(1,50)
    for amp,center,width in PEAKS:
        nearest=max(lo-center,center-hi,0)
        farthest=max(abs(lo-center),abs(hi-center))
        slow+=amp/(1+(farthest/width)**2)
        fast+=amp/(1+(nearest/width)**2)
    return lo,hi,slow,fast


def optimize(resolution):
    grid=resolution
    transitions={}
    lower_steps={}
    for j in range(-2*grid,2*grid+1):
        middle=F(j,2*grid)
        transitions[j]=coefficients(rate(middle),middle,grid)
        _,largest,slow,fast=band(j,2,grid)
        lower_steps[j]=[coefficients(rate_limit,largest,grid)[:2]
                        for rate_limit in (slow,fast)]
    steps=DEADLINE*grid
    size=2*grid+1
    unreachable=SCALE*2
    lower=[unreachable]*size
    upper=[unreachable]*size
    lower[grid]=upper[grid]=int(INITIAL*SCALE)
    all_paths=lower.copy()
    choices=[]
    for k in range(1,steps+1):
        bound=min(k,steps-k,grid)
        next_low=[unreachable]*size
        next_high=[unreachable]*size
        next_all=[unreachable]*size
        parent=bytearray(size)
        for j in range(-bound,bound+1):
            slot=j+grid
            for i in range(max(-grid,j-1),min(grid,j+1)+1):
                last=i+grid
                if lower[last]==unreachable:
                    continue
                al,cl,au,cu=transitions[i+j]
                lo=al*lower[last]//SCALE+cl
                hi=(au*upper[last]+SCALE-1)//SCALE+cu
                (a1,c1),(a2,c2)=lower_steps[i+j]
                bound_lo=min(a1*all_paths[last]//SCALE+c1,
                             a2*all_paths[last]//SCALE+c2)
                if bound_lo<next_all[slot]:
                    next_all[slot]=bound_lo
                if lo<next_low[slot]:
                    next_low[slot]=lo
                if hi<next_high[slot]:
                    next_high[slot]=hi
                    parent[slot]=i-j+1
        lower,upper,all_paths=next_low,next_high,next_all
        choices.append(parent)
    path=[0]
    for row in reversed(choices):
        j=path[-1]
        path.append(j+row[j+grid]-1)
    path.reverse()
    assert path[0]==path[-1]==0 and max(abs(j) for j in path)<=grid
    assert max(abs(j-i) for i,j in zip(path,path[1:]))<=1
    hi=int(INITIAL*SCALE)
    cache={}
    for i,j in zip(path,path[1:]):
        key=(i+j,abs(i-j))
        if key not in cache:
            smallest,_,slow,fast=band(*key,grid)
            cache[key]=[coefficients(rate_limit,smallest,grid)[2:]
                        for rate_limit in (slow,fast)]
        hi=max((a*hi+SCALE-1)//SCALE+c for a,c in cache[key])
    continuous_lo=F(all_paths[grid],SCALE)
    waveform_hi=F(hi,SCALE)
    return path,F(lower[grid],SCALE),F(upper[grid],SCALE),continuous_lo,waveform_hi


def main():
    for resolution in (24,72,216):
        path,lo,hi,continuous,witness=optimize(resolution)
        assert hi-lo<F(1,10**7) and hi<INITIAL and witness<INITIAL
        outer_lo=(continuous*10**7).__floor__()/10**7
        outer_hi=ceil(witness*10**7)/10**7
        print(f"1/h={resolution:3d}: grid optimum {float((lo+hi)/2):.10f}, "
              f"continuous global bracket [{outer_lo:.7f},{outer_hi:.7f}]")
        if resolution==216:
            samples=[path[k*resolution]/resolution for k in range(DEADLINE+1)]
            print("feasible gap shifts at integer times 0 through 12:")
            print(", ".join(f"{u:.5f}" for u in samples))
            if "--pulse" in sys.argv[1:]:
                print("full linear pulse: integer time/gap nodes, both divided by 216")
                for step,node in enumerate(path):
                    print(step,node)
    print("All pulse bounds, KMS population steps and endpoint constraints checked.")


if __name__=="__main__":
    main()
