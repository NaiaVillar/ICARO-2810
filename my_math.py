# **************************************************************************
# MISSION ICARO - EXERCISE 1: PHYSICAL MODEL & AEROSPACE TELEMETRY - physics
# Description: Mathematical function are used in this section
# **************************************************************************
from numpy import array, zeros,shape,diag, matmul, max, abs
import numpy as np

### SECTION 1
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

### SECTION 2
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

def LU_factorization(A,B):
    #we create a method by which we break into two arrays, U (Upper) and  L(lower), the main one to solve the ecuation
    N = len(A)
    L = zeros((N,N))
    U = zeros((N,N))
    #We calculate the U array
    for i in range(N):
        for j in range(i,N):
            suma = 0
            for k in range(i):
                suma += L[i][k] * U[k][j]
            U[i][j] = A[i][j] - suma
    #We fill the diagonal 
        L[i][i]= 1.0
        for j in range(i+1,N):
            suma = 0
            for k in range(i):
                suma += L[j][k] * U[k][i]
            L[j][i] = (A[j][i] - suma) / U[i][i]

    # (L * z = b)
    z = zeros((N))
    for i in range(N):
        suma = 0
        for k in range(i):
            suma += L[i][k] * z[k]
        z[i] = B[i] - suma

    # (U * x = z)
    x = zeros((N))
    for i in range(N - 1, -1, -1):
        suma = 0
        for k in range(i + 1, N):
            suma += U[i][k] * x[k]
        x[i] = (z[i] - suma) / U[i][i]

    return x
 
###SECTION 3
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
  
 #SECTION 6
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









