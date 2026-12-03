import numpy as np


 # 1. Matriz de acoplamiento del acelerometro 3D y voltajes medidos (mV)
M_calib = np . array ([[1.05 ,0.02 , -0.01] , [0.01 ,0.98 ,0.03] , [ -0.02 ,0.01 ,1.02]])
V_medido = np . array ([15.2 , -4.5 , 98.1])

 # 2. Ensayos en tunel de viento : Presion dinamica (Pa) y Fuerza Drag (N)
q_tunel = np . array ([500 , 1000 , 1500 , 2000 , 2500 , 3000])
F_drag_tunel = np . array ([12.1 , 25.3 , 37.8 , 51.0 , 62.5 , 76.2])

 # 3. Atmosfera Estandar (ISA): Altitud (m) y Densidad (kg/m^3)
altitudes_isa = np . array ([0 , 500 , 1000 , 1500 , 2000 , 2500])
densidades_isa = np . array ([1.225 , 1.167 , 1.112 , 1.058 , 1.007 , 0.957])

 # 4. Telemetria del Radar : Tiempo (s), Posicion X (m) y Posicion Y (m)
t_tel = np . linspace (0 , 8 , 17)
x_tel = np . array ([0 ,48 ,93 ,137 ,178 ,218 ,256 ,292 ,326 ,359 ,390 ,419 ,448 ,474 ,500 ,524 ,547])
y_tel = np . array ([0 ,85 ,160 ,225 ,280 ,325 ,360 ,385 ,400 ,405 ,400 ,385 ,360 ,325 ,280 ,225 ,160])

#  APARTADO 1


def my_norm (a):
 N= len (a)
 x=0
 for i in range (N):
      x= x + a[i]**2
 return np.sqrt (x)


def my_dot (u, v):
    N = len (u)
    y = 0
    for i in range (N):
        y = y+ u[i] * v[i]
    return y 

def My_gauss (A, b):
  
     # UNIVERSALIZACION (para que funcione siempre, no solo con nuestros datos): si b = 0, la solucion de A x = 0 es x = 0
     # if my_norm(b) == 0:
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


a = My_gauss (M_calib, V_medido)
print ("La aceleracion inicial es (m/s^2):", a)
print ("a_z = ", round (a[2], 1), "m/s^2, unos", round (a[2] / 9.81, 1), "g: es la aceleracion de lanzamiento, que domina en el eje z")

#APARTADO 2 
def my_vandermonde(x):
    m = len(x)
    n = 2
    V = np.zeros((m, n))
    for i in range(m):
        for j in range(n):
            V[i, j] = x[i] ** j
    return V

def my_transpose(A):
    (N, M) = np.shape(A)
    T = np.zeros((M, N))
    for i in range(N):
        for j in range(M):
            T[j, i] = A[i, j]
    return T

def my_matmul(A, B):
    (N, M) = np.shape(A)
    (M2, P) = np.shape(B)
    C = np.zeros((N, P))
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

slope, intercept, r_square = least_squares(q_tunel,F_drag_tunel)



#APARTADO 3


# Paso 1: buscamos un valor entre dos puntos. especificamente: 405 m. esta entre 0 m y 500 m, es decir, en el intervalo i = 0 (primer intervalo de la tabla).
def my_buscar_intervalo(x, xs):
    if x < xs[0] or x > xs[-1]:
        print("la altura esta fuera de la tabla ISA")
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            return i


# Paso 2: unir esos dos datos con una recta y evaluarla en x.
#   pendiente = (y1 - y0) / (x1 - x0)
#   y = y0 + pendiente * (x - x0)
def interpolar(x, xs, ys):
    i = my_buscar_intervalo(x, xs)
    x0 = xs[i]
    x1 = xs[i + 1]
    y0 = ys[i]
    y1 = ys[i + 1]
    pendiente = (y1 - y0) / (x1 - x0)
    return y0 + pendiente * (x - x0)


h = 405
rho = interpolar(h, altitudes_isa, densidades_isa)
# print("la densidad del aire a", h, "m es", rho, "kg/m^3")




#APARTADO 4 
# Derivacion numerica para tiempos igualmente espaciados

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

# Calculo de las componentes y del modulo de la velocidad

def calcular_velocidades(t, x, y):
    vx = derivar(t, x)
    vy = derivar(t, y)
    v = np.sqrt(vx**2 + vy**2)
    return vx, vy, v

vx, vy, v = calcular_velocidades (t_tel, x_tel, y_tel) 
# print ("La velocidad de la sonda es =", vx, vy, v)

#APARTADO 5 

#CdA = slope
#density = rho
def Dissipated_energy(CdA, densidad, v)
P = 0.5 * CdA * density * (v**3)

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

# print ("La energia disipada es =", Simpson_method (t_tel, Dissipated_energy(CdA, densidad, v)))
