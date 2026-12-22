"""Rational certificates of the exponential bases. Python >= 3.10.
The three tests of bases use no floating-point arithmetic.
"""
from fractions import Fraction as F
from math import prod, factorial

def exp_poly(x,degree):
    return sum(x**i/factorial(i) for i in range(degree+1))


L=F(693148,1000000)
if exp_poly(L,12)<=2:
    raise ArithmeticError("upper bound on log(2) failed")


def power2_upper(x):
    # For -3 <= x <= 3/16, 2^x <= exp((x+3)*L)/8.
    y=(x+3)*L
    if not 0<=y<3:
        raise ArithmeticError("Taylor range")
    tail=y**21/factorial(21)/(1-y/22)
    upper=(exp_poly(y,20)+tail)/8
    # Round up to keep the size of the product modest.
    return F(-((-upper*10**10)//1),10**10)


def certificate(h,goal,b=128):
    if b%128: raise ValueError("use a multiple of 128")
    p=prod(1+power2_upper(-3*(F(i,b)**2-F(h,32))) for i in range(b))
    ratio=(1<<(2*b+(32-5*h)*(b//128)))*p/goal**b
    if ratio>=1:
        raise ArithmeticError("certificate failed")
    print(f"h={h}: base < {goal} for B={b}. "
          f"Upper bound for (base/goal)^{b}: {F(-((-ratio*10**6)//1),10**6)}")


if __name__=="__main__":
    certificate(2,F(37,5))
    certificate(1,F(371,50))
    certificate(1,F(37,5),2048)
