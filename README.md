# The smallest ratio of the local hyper-Wiener index of a leaf and of the hyper-centroid of a tree

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

<!-- paper: add the Hexagon link here -->

A tree is a network without closed loops. The distance of two points of the tree is the number of steps from one to the other.
For a point x, take the distances d from x to all points of the tree and add up the numbers d(d+1). Call this sum W(x). It is
small for points in the middle of the tree and large for points at the outside. The points with the smallest W are called the
hyper-centroid of the tree. A leaf is a point with only one neighbor.

How close can a leaf come to the middle? In other words, how small can the ratio W(leaf) / W(middle) be in a tree with n points?
In 2016 Y.-H. Chen, H. Wang and X.-D. Zhang asked [1] whether the best tree is a path with n - 1 points and one more point that is
joined to the middle of the path. The note in this repository, [paper.tex](paper.tex), proves that this is true for every n from
7 on, and that no other tree is as good.

## The example with seven points

          w
          |
    o--o--v--o--o--o

The distances from v are 1 (to w), 1, 2 (to the left) and 1, 2, 3 (to the right). So W(v) = 2 + 2 + 6 + 2 + 6 + 12 = 30. The
distances from w are 1 (to v), 2, 3 and 2, 3, 4. So W(w) = 2 + 6 + 12 + 6 + 12 + 20 = 58. The ratio is 58/30 = 29/15 = 1.933...
There are 11 trees with seven points. All other leaves in these trees have a larger ratio.

| points | smallest ratio |
| ------ | -------------- |
| 7      | 29/15 = 1.933  |
| 8      | 13/7 = 1.857   |
| 9      | 54/31 = 1.742  |
| 10     | 69/41 = 1.683  |
| 16     | 239/169 = 1.414 |

The smallest ratio for n points is always between 1 + 6/n and 1 + 6/(n-2). The note has the exact formula. For six points the
answer is different: the path with five points and one more point at the second point of the path has the ratio 23/11, and the path
with one more point in the middle has 19/9, which is larger.

## The idea of the proof

Let u be the neighbor of the leaf w. The claim can be written as an upper bound for the sum of (h+1)(h-q) over all points except
u and w. Here h is the distance from u, and q is a number that depends only on n. A sum of this kind over a branch of the tree at u is
largest if the branch is a path, or if all its points are next to u. If no branch has more than half of the points, this is enough.
If one branch has more than half of the points, let x be the point of this branch that is next to u. The smallest value of W is at
most W(x), and this gives one more inequality. One multiplies it by a suitable number, adds it to the first one, and then the same
argument about branches works again.

## Check it

    python3 verify.py
    python3 second_check.py

They need Python 3.8 or later and no other packages, and each one takes about ten seconds. The last line has to be CONFIRMED. The
first program knows only the definitions. It finds the smallest ratio for all trees with at most 16 points. The second program
shares no code with the first one. It tests every step of the proof for all pairs of a tree and a leaf with 7 to 14 points and for
larger random trees, and it tests the inequalities between numbers for up to 302 points. Both programs run on GitHub after every
change. That the result holds for every n rests on the proof.

## Two other questions of the same paper

Chen, Wang and Zhang also proposed bounds for the largest ratio of two leaves and for the largest ratio of a leaf and the
hyper-centroid (Questions 4.2 and 4.4). Both bounds were refuted in December 2026 by others, with trees with 13 and 32 points [2]. The
first program checks these two trees, too.

How the work was made is stated in the Acknowledgments of the note.

## References

1. Y.-H. Chen, H. Wang and X.-D. Zhang, [Properties of the hyper-Wiener index as a local
   function](https://arxiv.org/abs/1702.05303v1), MATCH Communications in Mathematical and in Computer Chemistry 76 (2016), 745-760.
   Question 4.6.
2. ElonSG, issues [45879](https://github.com/the-omega-institute/trureturing/issues/45879) and
   [45899](https://github.com/the-omega-institute/trureturing/issues/45899) in the GitHub repository trureturing, 19 and 20 December
   2026.

## License and citation

Programs: MIT License. Note and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this
work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
