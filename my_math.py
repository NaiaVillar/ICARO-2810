# **************************************************************************
# MISSION ICARO - EXERCISE 1: PHYSICAL MODEL & AEROSPACE TELEMETRY - physics
# Description: Mathematical function are used in this section
# **************************************************************************
from numpy import array, zeros,shape,diag, matmul, max, abs, exp
import numpy as np

### SECTION 1
"""Solves the 3D accelerometer system iteratively without needing complex matrix inversions.
It is recommended here because the calibration matrix is strictly diagonally dominant, which
guarantees fast convergence and makes the algorithm simple to code from scratch"""
def my_norm (a):
    N= len (a)
    x=0
    for i in range (N):
        x= x + a[i]**2
    return np.sqrt (x)

def my_dot (A,x):
    N = len (x)
    y = np.zeros (N)
    for i in range (N):
        for j in range (N):
            y[i] = y[i] +A[i,j]* x[j]
    return y 
 
def my_Jacobi(A, b, tol=1e-6):
    N=len (b)
 
    R,x1,x2= np.zeros (N), np.zeros (N), np.zeros (N)

    LU= np.zeros ((N,N))
 
    LU [:,:] =A [:,:]

    for i in range (N): 
        LU [i,i]= 0
   
    while my_norm (x2 - x1) > tol or np.all(x2 == 0):     
        x1 = x2.copy()
        R = b - my_dot (LU, x1)
 
        for i in range (N):
         x2[i]= R[i]/A[i,i]
  return x2
result_my_jacobi =  my_Jacobi(A,b)

### SECTION 2
"""Fits a straight line to the wind tunnel data by minimizing the squared errors between measured
and predicted forces. This method is ideal for filtering out experimental sensor noise and accurately
finding the probe's drag area parameter ($C_D A$)."""
def my_vandermonde(x):
    m = len(x)
    n = 2
    V = zeros((m, n))
    for i in range(m):
        for j in range(n):
            V[i, j] = x[i] ** j
    return V

def my_transpose(A):
    (N, M) = shape(A)
    T = zeros((M, N))
    for i in range(N):
        for j in range(M):
            T[j, i] = A[i, j]
    return T

def my_matmul(A, B):
    (N, M) = shape(A)
    (M2, P) = shape(B)
    C = zeros((N, P))
    for i in range(N):          
        for j in range(P):      
            for k in range(M):  
                C[i, j] += A[i, k] * B[k, j]     
    return C

 def least_squares(A, B):
    # 1. Solve the normal equations using our own custom functions
    V = my_vandermonde(A)
    VT = my_transpose(V)
    C = my_matmul(VT, V)
    D = my_matmul(VT, B.reshape(-1, 1)).flatten()
    
    solution = my_Jacobi (C, D)
    intercept = float (solution[0])
    slope = float (solution[1])
    
    # 3. Calculate the R^2 coefficient of determination using summation formulas
    B_estimated = slope * A + intercept
    B_mean = np.sum(B) / len(B)
    
    squared_error = np.sum((B - B_estimated) ** 2)
    total_variation = np.sum((B - B_mean) ** 2)
    r_square = float(1.0 - (squared_error / total_variation))
    
    return slope, intercept, r_square

slope, intercept, r_square= least_squares(A,B)
 
###SECTION 3
"""Estimates the air density at unmeasured altitudes (such as apogee) by connecting adjacent ISA table
points with straight lines. It is recommended for standard atmosphere tables because it is fast,
easy to implement, and avoids the unrealistic curves of high-degree polynomials."""
# Paso 1: verificar en qué intervalo está la altura dada (h)
def my_buscar_intervalo(x, xs):
    if x < xs[0] or x > xs[-1]:
        print("la altura esta fuera de la tabla ISA")
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            return i

# Paso 2: unir esos dos datos con una recta y evaluarla en x. La recta ha de ser: y = y0 + pendiente * (x - x0)
def interpolar(x, xs, ys):
    i = my_buscar_intervalo(x, xs)
    x0 = xs[i]
    x1 = xs[i + 1]
    y0 = ys[i]
    y1 = ys[i + 1]
    pendiente = (y1 - y0) / (x1 - x0)
    return y0 + pendiente * (x - x0)
 density = interpolar(x,xs,ys)

###  SECTION 4 

 def derivar(t, posicion):
    N = len(t)
    dt = t[1] - t[0]
    velocidad = np.zeros(N)

    # Diferencia progresiva en el primer punto
    velocidad[0] = (posicion[1] - posicion[0]) / dt

    # Diferencias centrales en los puntos interiores
    for i in range(1, N - 1):
        velocidad[i] = (posicion[i + 1] - posicion[i - 1]) / (2 * dt)

    # Diferencia regresiva en el ultimo punto
    velocidad[-1] = (posicion[-1] - posicion[-2]) / dt

    return velocidad
  
def calcular_velocidades(t, x, y):
    vx = derivar(t, x)
    vy = derivar(t, y)
    v = np.sqrt(vx**2 + vy**2)
    return vx, vy, v
 vx, vy, v = calcular_velocidades(t, x, y)
 #SECTION 5
"""Integrates aerodynamic power over time to find the total mechanical energy lost to air resistance.
By fitting parabolas through groups of three equally spaced data points, it follows the curve of the 
power profile and achieves much better precision than simpler methods like the trapezoidal rule."""

CdA = Resultado [0] # Slope 
densidad = rho

P = 0.5 * CdA * densidad * (v**3)

def Simpson_method (t, y):

    dt = t[1] -t[0]
    area_total =0.0

    for i in range (0, len (y) -2, 2):

        y_izq = y[i]
        y_centr = y[i+1]
        y_der = y[i+2]

        area_parabola = dt/3 * (y_izq + 4*y_centr + y_der)

        area_total = area_total + area_parabola 

    return area_total
 area_total = Simpson_method(t,P)

# print ("La energia disipada es =", Simpson_method (t_tel, P))
 #SECTION 6
""" Combines the safety of the bisection method with the speed of Newton-Raphson 
to solve y(t) = 0. This two-step strategy safely narrows down the landing window
before quickly finding the exact ground impact time with high precision"""
def my_bisection(f):
    # We use bisection method to approach the function to the impact point
    a = 5.0
    b = 45.0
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
 x =  my_roots(f, dxfx)









