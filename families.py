"""
Exact independence polynomials of the tree families of Section 4.
A rooted tree is stored as the pair (A, B) of polynomials, where
    A = generating polynomial of the independent sets that contain the root,
    B = generating polynomial of the independent sets that avoid the root.
"""
from math import comb
from flint import fmpz_poly

x = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


def leaf():
    return (x, ONE)


def join(children):
    A, B = x, ONE
    for A_c, B_c in children:
        A *= B_c
        B *= A_c + B_c
    return (A, B)


def join_copies(child, k):
    A_c, B_c = child
    return (x * B_c**k, (A_c + B_c)**k)


def path(l):
    tree = leaf()
    for _ in range(l - 1):
        tree = join([tree])
    return tree


def C(l, *a):
    """C_l(a_1,...,a_d): a centre joined to v_1,...,v_d, where v_i carries
    a_i pendant paths on l vertices.  Note C(2, a, b, c) = T_{a,b,c}."""
    return join([join_copies(path(l), a_i) for a_i in a])


def Sym(*c):
    """Sym(c_0,...,c_h): every vertex at depth j has exactly c_j children."""
    tree = leaf()
    for c_j in reversed(c):
        tree = join_copies(tree, c_j)
    return tree



def I(tree):
    """The coefficients i_0, i_1, ..., i_alpha of I(T;x)."""
    A, B = tree
    return [int(i_k) for i_k in (A + B).coeffs()]


def is_unimodal(i):
    k, alpha = 0, len(i) - 1
    while k < alpha and i[k] <= i[k + 1]:
        k += 1
    while k < alpha and i[k] >= i[k + 1]:
        k += 1
    return k == alpha


def breaks(i):
    return [k for k in range(1, len(i) - 1) if i[k]**2 < i[k - 1] * i[k + 1]]


# Some sanity checks below:

if __name__ == "__main__":
    # the two 26-vertex trees of Kadrawi-Levit-Yosef-Mizrachi
    assert I(C(2, 3, 4, 4)) == [1, 26, 300, 2040, 9142, 28551, 63933, 103736,
                                121376, 100144, 55499, 18683, 2979, 51, 1]
    v1 = join([path(4), path(2), path(2)])          # v_1 carries a P_4 and two P_2's
    second = join([v1, join_copies(path(2), 3), join_copies(path(2), 4)])
    assert I(second) == [1, 26, 300, 2037, 9089, 28147, 62183, 98968, 112870,
                         90178, 48086, 15498, 2372, 48, 1]

    # Propositions 2.3 and 2.4: paths and stars
    for n in range(1, 25):
        assert I(path(n)) == [comb(n - k + 1, k) for k in range(len(I(path(n))))]
    for m in range(1, 25):
        assert I(Sym(m)) == [comb(m, k) + (k == 1) for k in range(m + 1)]

    # Proposition 5.3: I = Q + R with Q = prod f_{a_i}, R = x(1+2x)^S
    f = lambda t: (1 + 2*x)**t + x*(1 + x)**t
    for a in [(3, 4, 4), (1, 5, 9), (2, 2, 2, 7), (6, 6, 6, 6, 6)]:
        Q = ONE
        for a_i in a:
            Q *= f(a_i)
        R = x * (1 + 2*x)**sum(a)
        assert I(C(2, *a)) == [int(c) for c in (Q + R).coeffs()]

    print("families.py: all checks passed")