"""Second check for the note "The smallest ratio of the local hyper-Wiener index of a leaf and of the hyper-centroid of a tree".

It shares no code with verify.py. It tests every step of the proof. The letters are those of the note:

  w is a leaf, u its neighbor, D the set of the other M = n - 2 vertices, h the distance from u, W(x) the sum of d(d+1) over all
  distances d from x, v a vertex with the smallest W, a = floor(M/2), q = (2 + S(a) + S(M-a)) / (t(a) + t(M-a)), g(h) = (h+1)(h-q),
  Phi the sum of g over D, Z = (W(u) - W(v)) / 2. The theorem says that Phi + 2 is at most (q+2) Z.

1. It tests all equations and inequalities between numbers in the proof for M = 5, ..., 300.
2. It goes through all pairs of a tree and a leaf with 7 to 14 vertices. Such a pair is a rooted tree with the root u, and the
   rooted trees are listed by their sequences of depths. It tests every step for every pair, and larger trees by random choice.
3. It tests the lemma on convex functions with random functions.
4. It tests that w* is a leaf next to the hyper-centroid of T*_n for n up to 200.

Python 3, no packages:   python3 second_check.py
"""
import random
from fractions import Fraction as F

random.seed(20261224)


def need(condition, text, *where):
    if not condition:
        raise SystemExit("ERROR: %s %s" % (text, where if where else ""))


S = lambda m: m * (m + 1) * (m + 2) // 3
t = lambda m: m * (m + 3) // 2


class Numbers:
    """q and the functions that depend on it, for one M."""

    def __init__(self, M):
        self.M, self.a = M, M // 2
        self.b = M - self.a
        self.q = F(2 + S(self.a) + S(self.b), t(self.a) + t(self.b))
        self.eta = 3 * self.q - M

    def g(self, h):
        return (h + 1) * (h - self.q)

    def G(self, m):
        return S(m) - self.q * t(m)

    def L(self, r):
        M = self.M
        return 2 * r * r + 5 * (M + 2) * r - 3 * M * M + M + 30 - self.eta * ((r + 1) ** 2 + M + 2)

    def bound(self, m, r):
        """The number lambda of the note, and the upper bound for Phi - (q+2) Z in Case 2."""
        q = self.q
        if r == 0:
            lam = q + 2
            return lam, 3 * lam + max(m * (self.g(1) - lam), self.G(m) - lam * F(m * (m + 1), 2))
        lam = F(2 * m + 8, 3) - q
        return lam, 3 * lam + m * (self.g(1) - lam) + self.G(r) + lam * t(r)


# --------------------------------------------------------------------------------------------------- 1. the numbers


def numbers():
    steps = 0
    for M in range(5, 301):
        N = Numbers(M)
        a, q, eta = N.a, N.q, N.eta
        if M <= 60:
            need(all(S(m) == sum(j * (j + 1) for j in range(1, m + 1)) and t(m) == sum(j + 1 for j in range(1, m + 1)) and
                     N.G(m) == sum(N.g(j) for j in range(1, m + 1)) for m in range(M + 1)), "the sums S, t and G", M)
        need(N.G(a) + N.G(M - a) == -2, "equation (1)", M)
        need(eta == (F(4 * a + 6, a * (a + 3)) if M % 2 == 0 else F(5 * (a + 2), a * a + 4 * a + 2)) and 0 < eta < F(3, 2), "eta", M)
        rho = F(3 * a * (a + 3), a ** 3 + 3 * a * a + 2 * a + 3) if M % 2 == 0 else F(6 * (a * a + 4 * a + 2), 2 * a ** 3 + 9 * a * a + 13 * a + 12)
        need(2 / q == rho, "the number in the theorem", M)
        for m in range(1, M + 1):
            need(N.G(m) - m * N.g(1) == F(m * (m - 1), 6) * (2 * m + 8 - 3 * q), "equation (2)", M, m)
        # Case 1
        need(2 * a + 8 > 3 * q, "2a + 8 is larger than 3q", M)
        share = [N.g(1) + max(0, F(k - 1, 6) * (2 * k + 8 - 3 * q)) for k in range(1, a + 1)]
        need(all(x <= y for x, y in zip(share, share[1:])) and share[-1] == N.G(a) / a and all(x < share[-1] for x in share[:-1]), "the share", M)
        if M % 2 == 0:
            need(N.G(a) == -1, "G(a) = -1", M)
        else:
            need(N.G(a + 1) - N.G(a) == (a + 2) * (a + 1 - q) > 0 and N.G(a) < -1 and M * N.G(a) / a < -2, "G(a) for odd M", M)
        # Case 2
        lam, top = N.bound(M, 0)
        need(lam == q + 2 and top < -2, "Case 2, r = 0", M)
        need(M * (N.g(1) - lam) == -3 * q * M and 3 * lam - 3 * q * M < -2, "Case 2, r = 0, first number", M)
        need(3 * lam + N.G(M) - lam * F(M * (M + 1), 2) < 6 - F(2 * M * (M - 1), 3) < -2, "Case 2, r = 0, second number", M)
        for r in range(1, a):
            m = M - r
            lam, top = N.bound(m, r)
            need(0 < lam < q + 2 and 3 * lam == M - 2 * r + 8 - eta, "lambda", M, r)
            need(m * (N.g(1) - lam) == N.G(m) - lam * F(m * (m + 1), 2), "the two numbers for X are equal", M, r)
            need(N.G(r) + lam * t(r) - r * (N.g(1) + 2 * lam) == F(r * (r - 1), 6) * (16 - 2 * eta) >= 0, "the two numbers for the rest", M, r)
            need(3 * top + 6 == N.L(r), "the polynomial L", M, r)
            need(top < -2, "Case 2", M, r)
            need(r == 1 or N.L(r - 1) < N.L(r), "L increases", M, r)
            steps += 1
        need(N.L(a - 1) == (22 - 2 * a - eta * (a * a + 2 * a + 2) if M % 2 == 0 else 15 - 9 * a - eta * (a * a + 2 * a + 3)), "L(a-1)", M)
        need(M % 2 or a < 4 or eta * (a * a + 2 * a + 2) > 4 * a, "the last estimate", M)
    need(Numbers(6).L(2) == -1 and Numbers(4).L(1) == 4, "M = 6 is the first even number for which L(a-1) is negative")
    print("numbers: M = 5, ..., 300, %d pairs M, r in Case 2" % steps)


# ------------------------------------------------------------------------------------------ 2. all trees with a leaf


def rooted_trees(n):
    """All rooted trees with n vertices as sequences of depths, by the method of Beyer and Hedetniemi."""
    L = list(range(n))
    while True:
        yield L
        p = n - 1
        while p > 0 and L[p] == 1:
            p -= 1
        if p <= 0:
            return
        s = p - 1
        while L[s] != L[p] - 1:
            s -= 1
        L = L[:p]
        while len(L) < n:
            L.append(L[len(L) - (p - s)])


def test_pair(depths, N, count):
    """The root u has the number 0, the leaf w is added as the last vertex. Returns true if both sides of the theorem are equal."""
    n = len(depths) + 1
    parent, last = [None] * n, {}
    for i, d in enumerate(depths):
        parent[i] = last.get(d - 1)
        last[d] = i
    parent[n - 1] = 0
    dist = [[0] * n for _ in range(n)]
    for i in range(1, n):
        for j in range(i):
            dist[i][j] = dist[j][i] = dist[parent[i]][j] + 1
    W = [sum(d * (d + 1) for d in row) for row in dist]
    D, w, q = range(1, n - 1), n - 1, N.q
    h = dist[0]
    v = min(range(n), key=W.__getitem__)
    need(W[w] - W[0] == 2 * sum(h[y] + 1 for y in D) and W[0] == 2 + sum(h[y] * (h[y] + 1) for y in D), "W(w) and W(u)", depths)
    Phi, Z = sum(N.g(h[y]) for y in D), F(W[0] - W[v], 2)
    need(Z.denominator == 1 and Z >= 0, "Z", depths)
    difference = Phi + 2 - (q + 2) * Z
    ratio = F(W[w], W[v]) - 1 - 2 / q
    need((ratio > 0) == (difference < 0) and (ratio == 0) == (difference == 0), "the inequality for Phi is the theorem", depths)
    need(difference <= 0, "the theorem", depths)
    root = [None] * n                                                          # the branch of a vertex, by its neighbor of u
    for y in D:
        root[y] = y if parent[y] == 0 else root[parent[y]]
    branches = {}
    for y in D:
        branches.setdefault(root[y], []).append(y)
    for x, X in branches.items():
        s, B = sum(h[y] for y in X), sum(h[y] + 1 for y in D if root[y] != x)
        need(W[x] - W[0] == 2 * (3 + B - s), "W(x) - W(u)", depths)
        need(sum(N.g(h[y]) for y in X) <= max(len(X) * N.g(1), N.G(len(X))), "the lemma for one branch", depths)
    x = max(branches, key=lambda x: len(branches[x]))
    X, rest = branches[x], [y for y in D if root[y] != x]
    m, r = len(X), len(rest)
    if m <= N.b:
        count[0] += 1
        need(Phi <= -2, "Case 1", depths)
        need((Phi == -2) == (sorted(depths) == sorted([0] + list(range(1, N.a + 1)) + list(range(1, N.b + 1))) and sorted(map(len, branches.values())) == [N.a, N.b]),
             "equality in Case 1", depths)
    else:
        count[1 if r else 2] += 1
        need(r <= N.a - 1, "r is at most a - 1", depths)
        lam, top = N.bound(m, r)
        Delta = F(W[0] - W[x], 2)
        need(Delta <= Z, "Delta is at most Z", depths)
        middle = 3 * lam + sum(N.g(h[y]) - lam * h[y] for y in X) + sum(N.g(h[y]) + lam * (h[y] + 1) for y in rest)
        need(Phi - (q + 2) * Z <= Phi - lam * Delta == middle <= top < -2, "Case 2", depths)
    return difference == 0


def all_pairs():
    print("  n   pairs of a tree and a leaf   Case 1   Case 2 (r = 0 / r > 0)   equality")
    for n in range(7, 15):
        N, count, equal, pairs = Numbers(n - 2), [0, 0, 0], 0, 0
        for depths in rooted_trees(n - 1):
            pairs += 1
            equal += test_pair(depths, N, count)
        need(pairs == {7: 20, 8: 48, 9: 115, 10: 286, 11: 719, 12: 1842, 13: 4766, 14: 12486}[n], "the number of rooted trees")
        need(equal == 1, "equality for one pair")
        print(" %2d   %26d   %6d   %10d / %d%s   %d" % (n, pairs, count[0], count[2], count[1], " " * (10 - len(str(count[1]))), equal))


def random_pairs(rounds):
    """Two arms of random length and a few more vertices at random places, so that the ratio is small."""
    count = [0, 0, 0]
    for _ in range(rounds):
        n = random.randint(14, 45)
        N, extra = Numbers(n - 2), random.choice([0, 0, 1, 2, 5, 12])
        first = random.choice([0, random.randint(0, n - 2 - extra)])
        children = {0: []}
        size = 1
        for length in (first, n - 2 - extra - first):
            x = 0
            for _ in range(length):
                children[x].append(size)
                children[size] = []
                x, size = size, size + 1
        while size < n - 1:
            children[random.randrange(size)].append(size)
            children[size] = []
            size += 1
        depths, stack = [], [(0, 0)]
        while stack:
            x, d = stack.pop()
            depths.append(d)
            stack += [(y, d + 1) for y in children[x]]
        test_pair(depths, N, count)
    print("random larger trees: %d, Case 1: %d, Case 2 with r = 0: %d, Case 2 with r > 0: %d" % (rounds, count[0], count[2], count[1]))
    need(min(count) > 0, "all cases occur")


# ------------------------------------------------------------------------------------------ 3. the lemma, 4. the tree T*_n


def lemma(rounds):
    second = 0
    for _ in range(rounds):
        m = random.randint(1, 14)
        c = random.randint(-60, 30)
        phi = [None, random.randint(-20, 20)]                                  # a random convex function: the steps do not decrease
        for step in sorted(random.randint(c, c + 60) for _ in range(m)):
            phi.append(phi[-1] + step)
        depth = random.randint(1, m)
        distances = list(range(1, depth + 1)) + [random.randint(1, depth) for _ in range(m - depth)]
        total, all_near, path = sum(phi[h] for h in distances), m * phi[1], sum(phi[1:m + 1])
        need(total <= max(all_near, path), "the lemma")
        if total == path > all_near:
            second += 1
            need(sorted(distances) == list(range(1, m + 1)), "equality in the lemma")
    print("lemma: %d random convex functions, equality with a path %d times" % (rounds, second))
    need(second > 0, "equality occurs")


def special_trees():
    for n in range(7, 201):
        a, b = (n - 2) // 2, n - 2 - (n - 2) // 2
        place = [-i for i in range(a, 0, -1)] + list(range(b + 1))             # the path as whole numbers, the middle vertex is 0
        W = {x: sum(abs(x - y) * (abs(x - y) + 1) for y in place) + (abs(x) + 1) * (abs(x) + 2) for x in place}
        need(all(W[x] > W[0] for x in place if x), "the middle vertex is the hyper-centroid", n)
        leaf = sum((abs(y) + 1) * (abs(y) + 2) for y in place)
        need(leaf > W[0] and F(leaf, W[0]) == 1 + 2 / Numbers(n - 2).q, "the ratio of T*_n", n)
    print("T*_n for n = 7, ..., 200: the hyper-centroid is the middle vertex, and the ratio is that of the theorem")


numbers()
all_pairs()
random_pairs(1500)
lemma(40000)
special_trees()
print("\nCONFIRMED")
