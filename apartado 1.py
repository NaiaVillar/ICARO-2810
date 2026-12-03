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

print ("La aceleracion inicial es =", My_gauss (M_calib, V_medido))


a = My_gauss (M_calib, V_medido)
print ("La aceleracion inicial es (m/s^2):", a)
print ("a_z = ", round (a[2], 1), "m/s^2, unos", round (a[2] / 9.81, 1), "g: es la aceleracion de lanzamiento, que domina en el eje z")
