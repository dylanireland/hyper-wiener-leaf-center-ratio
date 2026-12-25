"""First check for the note "The smallest ratio of the local hyper-Wiener index of a leaf and of the hyper-centroid of a tree".

This program knows only the definitions and nothing of the proof.

  For a vertex x of a tree let ww(x) be the sum of d^2 + d over all vertices y, where d is the distance of x and y. The vertices
  v with the smallest ww(v) are the hyper-centroid. The program computes ww(w) / ww(v) for all leaves w of all trees with n
  vertices.
  T*_n is the path with n - 1 vertices together with one more vertex w* that is joined to a middle vertex of the path.

Python 3, no packages:   python3 verify.py
"""
from fractions import Fraction
from math import isqrt


def need(condition, text):
    if not condition:
        raise SystemExit("ERROR: " + text)


def tree(edges):
    neighbors = [[] for _ in range(len(edges) + 1)]
    for x, y in edges:
        neighbors[x].append(y)
        neighbors[y].append(x)
    return neighbors


def distances(neighbors, x):
    d = [None] * len(neighbors)
    d[x], order = 0, [x]
    for y in order:
        for z in neighbors[y]:
            if d[z] is None:
                d[z] = d[y] + 1
                order.append(z)
    need(len(order) == len(neighbors), "the graph is connected")
    return d


def ww(neighbors):
    return [sum(d * d + d for d in distances(neighbors, x)) for x in range(len(neighbors))]


def code(neighbors, x, parent=None):
    """Two trees have the same code if and only if there is an isomorphism that maps the start x to the start of the other tree."""
    return "(" + "".join(sorted(code(neighbors, y, x) for y in neighbors[x] if y != parent)) + ")"


def code_without_start(neighbors):
    """Take away all leaves again and again until one or two vertices are left, and use these as the start."""
    degree = [len(a) for a in neighbors]
    left, leaves = len(neighbors), [x for x, d in enumerate(degree) if d <= 1]
    while left > 2:
        left -= len(leaves)
        new = []
        for x in leaves:
            for y in neighbors[x]:
                degree[y] -= 1
                if degree[y] == 1:
                    new.append(y)
        leaves = new
    return min(code(neighbors, x) for x in leaves)


def all_trees(limit):
    """One tree of every type with n vertices, for n = 2, ..., limit. Every tree comes from a smaller one by adding a leaf."""
    level = [[(0, 1)]]
    for n in range(2, limit + 1):
        if n > 2:
            found = {}
            for edges in level:
                for x in range(n - 1):
                    new = edges + [(x, n - 1)]
                    found.setdefault(code_without_start(tree(new)), new)
            level = list(found.values())
        yield n, level


def special_tree(n):
    """The tree T*_n. Its vertex w* has the number n - 1."""
    return tree([(i, i + 1) for i in range(n - 2)] + [((n - 2) // 2, n - 1)])


def formula(n):
    """The number in Theorem 1."""
    a = (n - 2) // 2
    if n % 2 == 0:
        return 1 + Fraction(3 * a * (a + 3), a ** 3 + 3 * a ** 2 + 2 * a + 3)
    return 1 + Fraction(6 * (a * a + 4 * a + 2), 2 * a ** 3 + 9 * a ** 2 + 13 * a + 12)


# the values in Table 3 of the paper of Chen, Wang and Zhang, and the numbers of trees with n vertices
TABLE = {2: Fraction(1), 3: Fraction(2), 4: Fraction(2), 5: Fraction(13, 6), 6: Fraction(23, 11), 7: Fraction(29, 15), 8: Fraction(39, 21),
         9: Fraction(54, 31), 10: Fraction(69, 41)}
NUMBERS = {2: 1, 3: 1, 4: 2, 5: 3, 6: 6, 7: 11, 8: 23, 9: 47, 10: 106, 11: 235, 12: 551, 13: 1301, 14: 3159, 15: 7741, 16: 19320}

print("  n   trees   leaves   smallest ratio   for T*_n   leaves with this ratio")
for n, level in all_trees(16):
    need(len(level) == NUMBERS[n], "the number of trees")
    smallest, where, leaves = None, [], 0
    for edges in level:
        neighbors = tree(edges)
        values = ww(neighbors)
        least = min(values)
        for w in range(n):
            if len(neighbors[w]) == 1:
                leaves += 1
                ratio = Fraction(values[w], least)
                if smallest is None or ratio < smallest:
                    smallest, where = ratio, []
                if ratio == smallest:
                    where.append(code(neighbors, w))
    text = ""
    if n >= 5:
        special = special_tree(n)
        values = ww(special)
        ratio = Fraction(values[n - 1], min(values))
        need(ratio == formula(n), "the value of T*_n is the number in Theorem 1")
        text = str(ratio)
        if n != 6:
            need(set(where) == {code(special, n - 1)} and smallest == ratio, "only T*_n and w* have the smallest ratio")
        else:
            need(smallest < ratio, "for n = 6 another tree is better")
    if n in TABLE:
        need(smallest == TABLE[n], "the values in the table of Chen, Wang and Zhang")
    print(" %2d   %5d   %6d   %-14s   %-8s   %d" % (n, len(level), leaves, smallest, text, len(set(where))))


def broom(k, r):
    """The path 0, 1, ..., r and k more leaves at the vertex 1."""
    return tree([(i, i + 1) for i in range(r)] + [(1, r + 1 + i) for i in range(k)])


print("\nThe public counterexamples to the two other questions of Chen, Wang and Zhang (December 2026):")
neighbors = broom(7, 5)                       # Question 4.2, the largest ratio of two leaves
n, values = len(neighbors), ww(neighbors)
r = isqrt(4 * n) - (2 if 4 * n - isqrt(4 * n) ** 2 <= isqrt(4 * n) - 6 else 1)
bound = 1 + 3 * Fraction((r - 1) * (-r * r + (n - 3) * r + 2 * n) + 2 * r - 4 * n + 6, (r + 4) * r * (r - 1) + 6 * (3 * n - 2 * r - 3))
ratio = max(Fraction(values[x], values[y]) for x in range(n) for y in range(n) if len(neighbors[x]) == len(neighbors[y]) == 1)
print("  n = %d, two leaves: ratio %s, bound in Question 4.2: %s" % (n, ratio, bound))
need(n == 13 and ratio == Fraction(5, 2) > bound == Fraction(91, 37), "Question 4.2")
neighbors = broom(25, 6)                      # Question 4.4, the largest ratio of a leaf and the hyper-centroid
n, values = len(neighbors), ww(neighbors)
r = isqrt(2 * n) - (1 if 2 * n - isqrt(2 * n) ** 2 <= isqrt(2 * n) - 4 else 0)
bound = Fraction(-2 * r ** 3 + 3 * n * r * r - 3 * r * r + 3 * n * r - r, r ** 3 - 7 * r + 6 * n)
ratio = max(Fraction(values[x], min(values)) for x in range(n) if len(neighbors[x]) == 1)
print("  n = %d, a leaf and the hyper-centroid: ratio %s, bound in Question 4.4: %s" % (n, ratio, bound))
need(n == 32 and ratio == Fraction(581, 61) > bound == Fraction(28, 3), "Question 4.4")
print("\nCONFIRMED")
