# ****************************************************************************
# MISION ICARO - TEST DE MYMATH
# Description: Comprueba que las funciones de mymath.py dan el resultado
#              correcto en ejemplos sencillos cuya respuesta ya conocemos.
#              Si salen bien, intuimos que estan bien formuladas.
# ****************************************************************************

from numpy import array, linspace
from numpy.testing import assert_allclose

import my_math


################# FUNCIONES BASICAS

def test_my_norm():
    """La norma de (3, 4) es 5 (el triangulo 3-4-5)."""
    assert_allclose(my_math.my_norm(array([3.0, 4.0])), 5.0)


def test_my_dot():
    """[[1, 2], [3, 4]] por (1, 1) da (3, 7)."""
    A = array([[1.0, 2.0], [3.0, 4.0]])
    x = array([1.0, 1.0])
    assert_allclose(my_math.my_dot(A, x), array([3.0, 7.0]))


def test_my_transpose():
    """Al transponer, las filas pasan a ser columnas."""
    A = array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    esperado = array([[1.0, 4.0], [2.0, 5.0], [3.0, 6.0]])
    assert_allclose(my_math.my_transpose(A), esperado)


def test_my_matmul():
    """Multiplicar por [[0, 1], [1, 0]] intercambia las columnas."""
    A = array([[1.0, 2.0], [3.0, 4.0]])
    B = array([[0.0, 1.0], [1.0, 0.0]])
    esperado = array([[2.0, 1.0], [4.0, 3.0]])
    assert_allclose(my_math.my_matmul(A, B), esperado)


################# APARTADO 1: sistema lineal

def test_my_Jacobi():
    """4x + y = 6 y x + 3y = 7 tiene como solucion x = 1, y = 2."""
    A = array([[4.0, 1.0], [1.0, 3.0]])
    b = array([6.0, 7.0])
    assert_allclose(my_math.my_Jacobi(A, b), array([1.0, 2.0]), atol=1e-5)


################# APARTADO 2: regresion lineal

def test_regresion_lineal():
    """Los puntos de la recta y = 2x + 3 deben dar origen 3 y pendiente 2."""
    x = array([1.0, 2.0, 3.0, 4.0])
    y = 2.0 * x + 3.0
    c = my_math.regresion_lineal(x, y)  # c = [origen, pendiente]
    assert_allclose(c, array([3.0, 2.0]), atol=1e-8)


################# APARTADO 3: interpolacion

def test_interpolar():
    """Entre (0, 0), (1, 10) y (2, 20) la recta pasa por 5 en x = 0.5."""
    xs = array([0.0, 1.0, 2.0])
    ys = array([0.0, 10.0, 20.0])
    assert_allclose(my_math.interpolar(0.5, xs, ys), 5.0)
    assert_allclose(my_math.interpolar(1.5, xs, ys), 15.0)
    assert_allclose(my_math.interpolar(1.0, xs, ys), 10.0)  # justo en un dato


################# APARTADO 4: derivacion numerica

def test_derivar_recta():
    """La derivada de y = 3t + 2 es 3 en todos los puntos, tambien en los extremos."""
    t = linspace(0.0, 4.0, 9)
    y = 3.0 * t + 2.0
    assert_allclose(my_math.derivar(t, y), 3.0, atol=1e-10)


def test_derivar_parabola():
    """La derivada de y = t^2 es 2t (en los puntos interiores, con diferencias centrales)."""
    t = linspace(0.0, 4.0, 9)
    y = t ** 2
    d = array(my_math.derivar(t, y))
    assert_allclose(d[1:-1], 2.0 * t[1:-1], atol=1e-10)


################# APARTADO 5: integracion numerica

def test_trapecios():
    """El area bajo y = 2x entre 0 y 1 es 1 (un triangulo)."""
    x = linspace(0.0, 1.0, 11)
    assert_allclose(my_math.trapecios(x, 2.0 * x), 1.0)


def test_simpson():
    """La integral de y = 3x^2 entre 0 y 1 es 1."""
    x = linspace(0.0, 1.0, 11)
    assert_allclose(my_math.simpson(x, 3.0 * x ** 2), 1.0)


################# APARTADO 6: busqueda de raices

def test_newton():
    """La raiz positiva de x^2 - 4 es 2."""
    raiz = my_math.newton(lambda x: x ** 2 - 4.0, lambda x: 2.0 * x, 1.5)
    assert_allclose(raiz, 2.0, atol=1e-8)


def test_biseccion():
    """x^2 - 4 cambia de signo entre 0 y 3, y su raiz es 2."""
    raiz = my_math.biseccion(lambda x: x ** 2 - 4.0, 0.0, 3.0)
    assert_allclose(raiz, 2.0, atol=1e-8)


def run_all_tests():
    """Ejecuta todos los tests y escribe [PASS] por cada uno que sale bien."""
    tests = (
        test_my_norm,
        test_my_dot,
        test_my_transpose,
        test_my_matmul,
        test_my_Jacobi,
        test_regresion_lineal,
        test_interpolar,
        test_derivar_recta,
        test_derivar_parabola,
        test_trapecios,
        test_simpson,
        test_newton,
        test_biseccion,
    )

    for test in tests:
        test()
        print("[PASS]", test.__name__)

    print("Todos los", len(tests), "tests han salido bien.")


if __name__ == "__main__":
    run_all_tests()

#### REVISAR: regresion_lineal(x, y) se espera que devuelva [origen, pendiente]. Si devuelve primero la pendiente, hay q cambiar el orden del array([3.0, 2.0]).
# newton(f, df, x0) y biseccion(f, a, b) deben devolver solo la raíz, no una tupla con las iteraciones.
