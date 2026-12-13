"""A standard-library exact prime test. Large inputs use the reference AKS test."""

from math import gcd, isqrt

from schur_receipt import trial_prime


def is_perfect_power(n):
    length = n.bit_length()
    for exponent in range(2, length+1):
        left, right = 2, 1 << ((length + exponent - 1) // exponent)
        while left <= right:
            middle = (left + right) // 2
            value = middle**exponent
            if value == n:
                return True
            if value < n:
                left = middle + 1
            else:
                right = middle - 1
    return False


def cyclic_product(a, b, modulus):
    size = len(a)
    answer = [0] * size
    active = [(i, y) for i, y in enumerate(b) if y]
    for i, x in enumerate(a):
        if x:
            for j, y in active:
                answer[(i+j) % size] += x*y
    return [x % modulus for x in answer]


def linear_power(a, n, r):
    factor = [a % n, 1] + [0] * (r-2)
    exponent = n
    result = [1] + [0] * (r-1)
    while exponent:
        if exponent & 1:
            result = cyclic_product(result, factor, n)
        exponent >>= 1
        if exponent:
            factor = cyclic_product(factor, factor, n)
    return result


def aks_prime(n):
    if n < 1 << 18:
        return trial_prime(n)
    if is_perfect_power(n):
        return False
    length = n.bit_length()
    minimum_order = length*length
    r = 2
    while True:
        common = gcd(r, n)
        if 1 < common < n:
            return False
        if r >= n:
            return True
        if common == 1:
            product = 1
            for _ in range(minimum_order):
                product = product*n % r
                if product == 1:
                    break
            else:
                break
        r += 1
    phi = sum(gcd(a, r) == 1 for a in range(1, r+1))
    # The slightly larger integer bounds avoid floating-point comparisons.
    for a in range(1, (isqrt(phi)+1)*length+1):
        expected = [0] * r
        expected[0] = a % n
        expected[n % r] = (expected[n % r] + 1) % n
        if linear_power(a, n, r) != expected:
            return False
    return True
