# ****************************************************************************
# MISION ICARO - TEST DE MY_MATH
# Description: Comprueba que las funciones de my_math.py dan el resultado
#              correcto en ejemplos sencillos cuya respuesta ya conocemos.
#              Si salen bien, intuimos que estan bien formuladas.
# ****************************************************************************

from numpy import array, linspace
from numpy.testing import assert_allclose

import my_math


################# APARTADO 1: sistema lineal

def test_my_norm():
    """La norma de (3, 4) es 5 (el triangulo 3-4-5)."""
    assert_allclose(my_math.my_norm(array([3.0, 4.0])), 5.0)


def test_my_dot():
    """[[1, 2], [3, 4]] por (1, 1) da (3, 7)."""
    A = array([[1.0, 2.0], [3.0, 4.0]])
    x = array([1.0, 1.0])
    assert_allclose(my_math.my_dot(A, x), array([3.0, 7.0]))


def test_my_jacobi():
    """4x + y = 6 y x + 3y = 7 tiene como solucion x = 1, y = 2."""
    A = array([[4.0, 1.0], [1.0, 3.0]])
    b = array([6.0, 7.0])
    assert_allclose(my_math.my_Jacobi(A, b), array([1.0, 2.0]), atol=1e-5)


################# APARTADO 2: regresion lineal

def test_my_vandermonde():
    """Para x = (1, 2, 3) las columnas son x^0 (unos) y x^1 (los propios x)."""
    esperado = array([[1.0, 1.0], [1.0, 2.0], [1.0, 3.0]])
    assert_allclose(my_math.my_vandermonde(array([1.0, 2.0, 3.0])), esperado)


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


def test_least_squares_method():
    """Los puntos de la recta y = 2x + 3 dan pendiente 2, intercepto 3 y R^2 = 1."""
    x = array([1.0, 2.0, 3.0, 4.0])
    y = 2.0 * x + 3.0
    pendiente, intercepto, r_cuadrado = my_math.least_squares_method(x, y)
    assert_allclose([pendiente, intercepto, r_cuadrado], [2.0, 3.0, 1.0], atol=1e-4)


################# APARTADO 3: interpolacion

def test_my_buscar_intervalo():
    """405 m esta en el primer intervalo (0-500) y 700 m en el segundo (500-1000)."""
    xs = array([0.0, 500.0, 1000.0])
    assert my_math.my_buscar_intervalo(405.0, xs) == 0
    assert my_math.my_buscar_intervalo(700.0, xs) == 1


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
    assert_allclose(my_math.derivar(t, 3.0 * t + 2.0), 3.0, atol=1e-10)


def test_derivar_parabola():
    """La derivada de y = t^2 es 2t (en los puntos interiores, con diferencias centrales)."""
    t = linspace(0.0, 4.0, 9)
    d = my_math.derivar(t, t ** 2)
    assert_allclose(d[1:-1], 2.0 * t[1:-1], atol=1e-10)


def test_calcular_velocidades():
    """Si x = 3t e y = 4t, entonces vx = 3, vy = 4 y el modulo es 5."""
    t = linspace(0.0, 4.0, 9)
    vx, vy, v = my_math.calcular_velocidades(t, 3.0 * t, 4.0 * t)
    assert_allclose(vx, 3.0, atol=1e-10)
    assert_allclose(vy, 4.0, atol=1e-10)
    assert_allclose(v, 5.0, atol=1e-10)


################# APARTADO 5: integracion numerica

def test_simpson_method():
    """La integral de y = 3x^2 entre 0 y 1 es 1."""
    x = linspace(0.0, 1.0, 11)
    assert_allclose(my_math.Simpson_method(x, 3.0 * x ** 2), 1.0)


################# APARTADO 6: busqueda de raices

def test_my_bisection():
    """La raiz de f(x) = x - 17 es 17, y la biseccion devuelve un intervalo que la contiene."""
    a, b = my_math.my_bisection(lambda x: x - 17.0)
    assert a <= 17.0 <= b
    assert b - a <= 1.0


def test_my_newton():
    """Partiendo de la semilla 1.5 (entre 1 y 2), la raiz de x^2 - 4 es 2."""
    raiz = my_math.my_newton(lambda x: x ** 2 - 4.0, lambda x: 2.0 * x, 1.0, 2.0)
    assert_allclose(raiz, 2.0, atol=1e-8)


def test_my_roots():
    """La raiz de x^2 - 289 es 17 (biseccion primero y Newton despues)."""
    raiz = my_math.my_roots(lambda x: x ** 2 - 289.0, lambda x: 2.0 * x)
    assert_allclose(raiz, 17.0, atol=1e-8)


def run_all_tests():
    """Ejecuta todos los tests y escribe [PASS] por cada uno que sale bien."""
    tests = (
        # Apartado 1
        test_my_norm,
        test_my_dot,
        test_my_jacobi,
        # Apartado 2
        test_my_vandermonde,
        test_my_transpose,
        test_my_matmul,
        test_least_squares_method,
        # Apartado 3
        test_my_buscar_intervalo,
        test_interpolar,
        # Apartado 4
        test_derivar_recta,
        test_derivar_parabola,
        test_calcular_velocidades,
        # Apartado 5
        test_simpson_method,
        # Apartado 6
        test_my_bisection,
        test_my_newton,
        test_my_roots,
    )

    for test in tests:
        test()
        print("[PASS]", test.__name__)

    print("Todos los", len(tests), "tests han salido bien.")


if __name__ == "__main__":
    run_all_tests()
