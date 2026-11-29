# **************************************************************************
# MISSION ICARO - EXERCISE 1: PHYSICAL MODEL & AEROSPACE TELEMETRY - physics
# Description: Mathematical function are used in this section
# **************************************************************************
import numpy as np
# SECTION !
def my_norm (a):
 N= len (a)
 x=0
 for i in range (N):
      x= x + a[i]**2
 return np.sqrt (x)
  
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

# SECTION 2

