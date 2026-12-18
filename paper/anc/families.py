"""Generators for the variable instruction list and finite families of signs and grids."""
from fractions import Fraction
from itertools import permutations, product
from math import factorial


def compile_test(g, words, accepts):
    """Compile a Boolean predicate on signed words. Fixed points are tested at the root.

    P_0 is the identity. P_1 through P_g are inputs. All later P registers
    are forced by equations. Boolean numbering starts separately at b_0.
    """
    if any(not 1 <= abs(x) <= g for w in words for x in w):
        raise ValueError("generator outside alphabet")
    out = [(1, 0, 0, 0)]
    for x in range(1, g+1):
        out.append((2, x, g+x, 0))
    last = 2*g
    out.append((3, 0, 0, 0))  # true
    for reg, word in enumerate(words, 1):
        value = 0
        for x in word:
            last += 1
            out.append((2, value, x if x > 0 else g-x, last))
            value = last
        out.append((3, reg, value, 0))
    next_bit = len(words)+1
    def nand(i, j):
        nonlocal next_bit
        r = next_bit
        next_bit += 1
        out.append((4, i, j, r))
        return r
    def negate(i):
        return nand(i, i)
    answer = negate(0)
    for bits in product((0, 1), repeat=len(words)):
        if accepts(bits):
            term = 0
            for i, b in enumerate(bits, 1):
                term = negate(nand(term, i if b else negate(i)))
            answer = nand(negate(answer), negate(term))
    out.append((5, answer, 0, 0))
    return out


def walsh(a, b):
    return 1 - 2*((a & b).bit_count() % 2)


def pauli_columns(n, a, b, sign):
    """Signed permutation columns (destination, coefficient), on n=2**r points."""
    if n < 1 or n & (n-1) or not (0 <= a < n and 0 <= b < n and sign in (-1, 1)):
        raise ValueError("Pauli index")
    return tuple((j ^ a, sign * walsh(b, j)) for j in range(n))


def real_design(d, length):
    """Yield reference weight, rows of W as sparse signed coordinates, squared denominator.

    Each coefficient is its stored sign divided by the square root of the last item.
    Different labels may give the same matrix and are retained separately.
    """
    n = d*length
    weight = Fraction(1, factorial(n)*(n+2))
    for grid in permutations(range(n)):
        for col in range(length):
            yield 2*weight/length, tuple(((grid[r*length+col], 1),) for r in range(d)), 1
        for signs in product((-1, 1), repeat=n):
            row = tuple(zip(grid, signs))
            yield (n*weight/2**n, tuple(row[r*length:(r+1)*length] for r in range(d)), length)


def fixed_tag(size, label, x):
    """Negative Fourier transforms at both sites. Output index at C given x at B."""
    return (label-x) % (100*size)


def hash_value(rows, x):
    """Binary row masks and input as integers, bit 0 first."""
    return sum((1-walsh(row, x))//2 << i for i, row in enumerate(rows))


def signal_projector(t, sign):
    """Two diagonal probabilities and the sign of the off-diagonal square root."""
    return (1-t, t, sign)
