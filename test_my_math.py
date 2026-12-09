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
    """The norm of (3, 4) is 5 (the 3-4-5 triangle)."""
    assert_allclose(my_math.my_norm(array([3.0, 4.0])), 5.0)


def test_my_dot():
    """[[1, 2, 3], [4, 5, 6]] times (1, 2, 3) gives (14, 32)."""
    A = array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    x = array([1.0, 2.0, 3.0])
    assert_allclose(my_math.my_dot(A, x), array([14.0, 32.0]))
    assert_allclose(my_math.my_dot(array([1.0, 2.0, 3.0]), array([4.0, -5.0, 6.0])), 12.0)


def test_my_gauss():
    """4x + y = 6 and x + 3y = 7 have the solution x = 1, y = 2."""
    A = array([[4.0, 1.0], [1.0, 3.0]])
    b = array([6.0, 7.0])
    assert_allclose(my_math.my_gauss(A, b), array([1.0, 2.0]), atol=1e-5)


################# APARTADO 2: regresion lineal

def test_my_vandermonde():
    """For x = (1, 2, 3), the columns are x^0 (ones) and x^1 (the x values)."""
    expected = array([[1.0, 1.0], [1.0, 2.0], [1.0, 3.0]])
    assert_allclose(my_math.my_vandermonde(array([1.0, 2.0, 3.0])), expected)


def test_my_transpose():
    """Transposing changes rows into columns."""
    A = array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    expected = array([[1.0, 4.0], [2.0, 5.0], [3.0, 6.0]])
    assert_allclose(my_math.my_transpose(A), expected)


def test_my_matmul():
    """Multiplying by [[0, 1], [1, 0]] swaps the columns."""
    A = array([[1.0, 2.0], [3.0, 4.0]])
    B = array([[0.0, 1.0], [1.0, 0.0]])
    expected = array([[2.0, 1.0], [4.0, 3.0]])
    assert_allclose(my_math.my_matmul(A, B), expected)


def test_least_squares_method():
    """Points on y = 2x + 3 give slope 2, intercept 3, and R^2 = 1."""
    x = array([1.0, 2.0, 3.0, 4.0])
    y = 2.0 * x + 3.0
    slope, intercept, r_squared = my_math.least_squares_method(x, y)
    assert_allclose([slope, intercept, r_squared], [2.0, 3.0, 1.0], atol=1e-4)


################# APARTADO 3: interpolacion

def test_my_find_interval():
    """405 m is in the first interval (0-500), and 700 m is in the second (500-1000)."""
    xs = array([0.0, 500.0, 1000.0])
    assert my_math.my_find_interval(405.0, xs) == 0
    assert my_math.my_find_interval(700.0, xs) == 1


def test_my_interpolate():
    """The line through (0, 0), (1, 10), and (2, 20) has value 5 at x = 0.5."""
    xs = array([0.0, 1.0, 2.0])
    ys = array([0.0, 10.0, 20.0])
    assert_allclose(my_math.my_interpolate(0.5, xs, ys), 5.0)
    assert_allclose(my_math.my_interpolate(1.5, xs, ys), 15.0)
    assert_allclose(my_math.my_interpolate(1.0, xs, ys), 10.0)  # justo en un dato


################# APARTADO 4: derivacion numerica

def test_my_differentiate_line():
    """The derivative of y = 3t + 2 is 3 at every point, including the endpoints."""
    t = linspace(0.0, 4.0, 9)
    assert_allclose(my_math.my_differentiate(t, 3.0 * t + 2.0), 3.0, atol=1e-10)


def test_my_differentiate_parabola():
    """The derivative of y = t^2 is 2t at interior points using central differences."""
    t = linspace(0.0, 4.0, 9)
    d = my_math.my_differentiate(t, t ** 2)
    assert_allclose(d[1:-1], 2.0 * t[1:-1], atol=1e-10)


def test_calculate_velocities():
    """If x = 3t and y = 4t, then vx = 3, vy = 4, and the magnitude is 5."""
    t = linspace(0.0, 4.0, 9)
    vx, vy, v = my_math.calculate_velocities(t, 3.0 * t, 4.0 * t)
    assert_allclose(vx, 3.0, atol=1e-10)
    assert_allclose(vy, 4.0, atol=1e-10)
    assert_allclose(v, 5.0, atol=1e-10)


################# APARTADO 5: integracion numerica

def test_simpson_method():
    """The integral of y = 3x^2 from 0 to 1 is 1."""
    x = linspace(0.0, 1.0, 11)
    assert_allclose(my_math.simpson_method(x, 3.0 * x ** 2), 1.0)


################# APARTADO 6: busqueda de raices

def test_my_bisection():
    """The root of f(x) = x - 17 is 17, and bisection returns an interval containing it."""
    a, b = my_math.my_bisection(lambda x: x - 17.0)
    assert a <= 17.0 <= b
    assert b - a <= 1.0


def test_my_newton():
    """Starting from 1.5 (between 1 and 2), Newton's method finds the root 2 of x^2 - 4."""
    root = my_math.my_newton(lambda x: x ** 2 - 4.0, lambda x: 2.0 * x, 1.0, 2.0)
    assert_allclose(root, 2.0, atol=1e-8)


def test_my_roots():
    """The root of x^2 - 289 is 17 (bisection followed by Newton's method)."""
    root = my_math.my_roots(lambda x: x ** 2 - 289.0, lambda x: 2.0 * x)
    assert_allclose(root, 17.0, atol=1e-8)


def run_all_tests():
    """Ejecuta todos los tests y escribe [PASS] por cada uno que sale bien."""
    tests = (
        # Apartado 1
        test_my_norm,
        test_my_dot,
        test_my_gauss,
        # Apartado 2
        test_my_vandermonde,
        test_my_transpose,
        test_my_matmul,
        test_least_squares_method,
        # Apartado 3
        test_my_find_interval,
        test_my_interpolate,
        # Apartado 4
        test_my_differentiate_line,
        test_my_differentiate_parabola,
        test_calculate_velocities,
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

    print("\nAll", len(tests), "math tests are correct.")


if __name__ == "__main__":
    run_all_tests()
