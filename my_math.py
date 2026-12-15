# **************************************************************************
# MISSION ICARO - EXERCISE 1: PHYSICAL MODEL & AEROSPACE TELEMETRY - math
# Description: Mathematical function are used in this section
# **************************************************************************
from numpy import zeros,shape 
import numpy as np

### SECTION 1
"""Solves the 3D accelerometer system directly without needing complex matrix inversions.
It is recommended here because the calibration matrix is strictly diagonally dominant, which
guarantees fast convergence and makes the algorithm simple to code from scratch"""
def my_norm (a):    #calcula el modulo del vector
 N= len (a)
 x=0
 for i in range (N):
      x= x + a[i]**2
 return np.sqrt (x)


def my_dot(u, v):       #producto escalar
    # If u is a vector, multiply matching values and add them.
    if np.ndim(u) == 1:         # np.ndim(u) == 1 means “u is a vector.” Otherwise, it assumes u is a matrix and v is a compatible vector. 
        result = 0
        for i in range(len(u)):
            result += u[i] * v[i]
        return result

    # Otherwise, u must be a matrix, so multiply each row of the matrix by the vector.
    rows, columns = shape(u)
    result = zeros(rows)
    for i in range(rows):
        for j in range(columns):
            result[i] += u[i, j] * v[j]
    return result



def my_gauss (A, b):
     # GENERALIZATION (so it always works, not just with our data): if b = 0, the solution to A x = 0 is x = 0
     #  return np.zeros(N)
    N = len(b) 
    x = np.zeros (N)

    for i in range (N):

        for k in range (i+1, N):

            c = A[k,i]/A[i,i]

            A[k,:] = A[k,:] - c*A[i,:]

            b[k] = b[k] - c*b[i]

    for i in range (N-1, -1, -1):

        x[i] = (( b[i] - my_dot (A[i, 1+i:], x[i+1:])) / A[i,i])

    return x 

### SECTION 2
"""Fits a straight line to the wind tunnel data by minimizing the squared errors between measured
and predicted forces. This method is ideal for filtering out experimental sensor noise and accurately
finding the probe's drag area parameter (C_D A)."""
def my_vandermonde(x):      #crea V, con una columna de 1 y otra con las x
    m = len(x)
    n = 2
    V = zeros((m, n))
    for i in range(m):
        for j in range(n):
            V[i, j] = x[i] ** j
    return V

def my_transpose(A):    #cambia filas por columnas
    (N, M) = shape(A)
    T = zeros((M, N))
    for i in range(N):
        for j in range(M):
            T[j, i] = A[i, j]
    return T

def my_matmul(A, B):      #multiplica matrices
    (N, M) = shape(A)
    (M2, P) = shape(B)
    C = zeros((N, P))
    for i in range(N):          
        for j in range(P):      
            for k in range(M):  
                C[i, j] += A[i, k] * B[k, j]     
    return C

def least_squares_method(A, B):
    # 1. Solve the normal equations using our own custom functions
    V = my_vandermonde(A)
    VT = my_transpose(V)
    C = my_matmul(VT, V)
    D = my_matmul(VT, B.reshape(-1, 1)).flatten()
    
    solution = my_gauss (C, D)
    intercept = float (solution[0])
    slope = float (solution[1])
    
    # 3. Calculate the R^2 coefficient of determination using summation formulas
    B_estimated = slope * A + intercept
    B_mean = np.sum(B) / len(B)
    
    squared_error = np.sum((B - B_estimated) ** 2)
    total_variation = np.sum((B - B_mean) ** 2)
    r_square = float(1.0 - (squared_error / total_variation))
    
    return slope, intercept, r_square

 
###SECTION 3
"""Estimates the air density at unmeasured altitudes (such as apogee) by connecting adjacent ISA table
points with straight lines. It is recommended for standard atmosphere tables because it is fast,
easy to implement, and avoids the unrealistic curves of high-degree polynomials."""
# Step 1: check which interval the given altitude (h) falls into
def my_find_interval(x, xs):
    if x < xs[0] or x > xs[-1]:
        print("la altura esta fuera de la tabla ISA")
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            return i

# Step 2: connect these two data points with a line and evaluate it at x. The line must be: y = y0 + slope * (x - x0)
def my_interpolate(x, xs, ys):
    i = my_find_interval(x, xs)
    x0 = xs[i]
    x1 = xs[i + 1]
    y0 = ys[i]
    y1 = ys[i + 1]
    slope = (y1 - y0) / (x1 - x0)
    return y0 + slope * (x - x0)

###  SECTION 4 

def my_differentiate(t, position):
    N = len(t)
    dt = t[1] - t[0]
    velocity = np.zeros(N)

# Forward difference at the first point
    velocity[0] = (-3 * position[0] + 4 * position[1] - position[2]) / (2 * dt)

# Central differences at interior points
    for i in range(1, N - 1):
        velocity[i] = (position[i + 1] - position[i - 1]) / (2 * dt)

# Backward difference at the last point
    velocity[-1] = (3 * position[-1] - 4 * position[-2] + position[-3]) / (2 * dt)

    return velocity
  
def calculate_velocities(t, x, y):
    vx = my_differentiate(t, x)
    vy = my_differentiate(t, y)
    v = np.sqrt(vx**2 + vy**2)
    return vx, vy, v
 #SECTION 5
"""Integrates aerodynamic power over time to find the total mechanical energy lost to air resistance
through Simpson method. By fitting parabolas through groups of three equally spaced data points, it 
follows the curve of the power profile and achieves much better precision than simpler methods like
the trapezoidal rule."""

def simpson_method(t, y):

    dt = t[1] -t[0]
    total_area = 0.0

    for i in range (0, len (y) -2, 2):

        y_left = y[i]
        y_center = y[i+1]
        y_right = y[i+2]

        area_parabola = dt/3 * (y_left + 4*y_center + y_right)

        total_area = total_area + area_parabola

    return total_area

 #SECTION 6
""" Combines the safety of the bisection method with the speed of Newton-Raphson 
to solve y(t) = 0. This two-step strategy safely narrows down the landing window
before quickly finding the exact ground impact time with high precision"""
def my_bisection(f):
    # We use bisection method to approach the function to the impact point
    a = 5.0
    b = 45.0
    while abs(a - b) > 1:
        midpoint = (a + b) / 2
        if f(midpoint) * f(b) < 0:
            a = midpoint
        else:
            b = midpoint
    return a,b

def my_newton(f, derivative, a, b):
    # We apply the Newton method to approximate to the point taking Xm as a seed
    dx = 1.0
    tolerance = 1e-12
    current_guess = (a + b) / 2
    while abs(dx) > tolerance:
        dx = -f(current_guess) / derivative(current_guess)
        current_guess = dx + current_guess
    return current_guess

def my_roots(f, derivative):
    a, b = my_bisection(f)
    return my_newton(f, derivative, a, b)

