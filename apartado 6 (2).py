import numpy as np
from numpy import exp


def f(t,speed):
    return 400 - speed * (t - 5) - 150 * exp(-0.2 * (t - 5))


def dxfx(x, speed):
    return -speed + 30 * exp(-0.2 * (t - 5))


def my_bisection(f):
    # We use bisection method to approach the function to the impact point
    a = 5.0
    b = 17.0
    tolerance = 1e-15

    while abs(a - b) > 1:
        Xm = (a + b) / 2
        if f(Xm) * f(b) < 0:
            a = Xm
        else:
            b = Xm
    return a,b

def my_newton(f, dxfx,a,b):
    # We apply the Newton method to approximate to the point taking Xm as a seed
    dx = 1.0
    tolerance = 1e-12
    X0 = (a + b) / 2
    while abs(dx) > tolerance:
        dx = -f(X0) / dxfx(X0)
        X0 = dx + X0

    return X0

def my_roots(f, dxfx):
    a, b = my_bisection(f)
    return my_newton(f, dxfx,a,b)

impact_point = impact_prediction(f, dxfx)
print(impact_point)
    
