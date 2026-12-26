#!/usr/bin/env python3
"""Counts the kinds of triangle in the point sets named in the paper, without rounding.  Python standard library only.
Regular polygons: chords are named by the number of steps, so two triples are congruent exactly when their three step numbers agree.
Lattice sets: squared distances are whole numbers."""
import itertools
def count(n, dist, flat):
    T = {tuple(sorted((dist(i, j), dist(i, k), dist(j, k)))) for i, j, k in itertools.combinations(range(n), 3)}
    return sum(not flat(t) for t in T), len(T)                            # without flat triples, with them
def polygon(n, centre=False):
    # the radius equals a chord only for n divisible by 6 (n = 6: the side); a triple with the centre is flat when its chord is a diameter
    r = 1 if n == 6 else 0; assert not centre or n == 6 or n % 6
    d = lambda i, j: r if n in (i, j) else min((i-j) % n, (j-i) % n)
    return count(n+centre, d, lambda t: centre and n % 2 == 0 and t == tuple(sorted((r, r, n//2))))
def lattice(P, h):                                                        # h = 0: square lattice, h = 1: triangular lattice
    q = lambda i, j: (lambda x, y: x*x+h*x*y+y*y)(P[i][0]-P[j][0], P[i][1]-P[j][1])
    return count(len(P), q, lambda t: 2*(t[0]*t[1]+t[1]*t[2]+t[0]*t[2]) == t[0]**2+t[1]**2+t[2]**2)     # Heron: area zero
ok = True
def show(name, points, got, want):
    global ok; ok &= got == want; print(f'{name}: {points} points, {got[0]} kinds, {got[1]} with flat ones' + ('' if got == want else f'   EXPECTED {want}'))
for n, k in zip(range(3, 14), (1, 1, 2, 3, 4, 5, 7, 8, 10, 12, 14)): show(f'regular {n}-gon', n, polygon(n), (k, k))
show('square with its centre', 5, polygon(4, True), (2, 3)); show('regular hexagon with its centre', 7, polygon(6, True), (4, 5))
show('regular octagon with its centre', 9, polygon(8, True), (8, 9)); show('regular 9-gon with its centre', 10, polygon(9, True), (11, 11))
show('regular 10-gon with its centre', 11, polygon(10, True), (12, 13))
show('triangle of ten points of the triangular lattice', 10, lattice([(i, j) for i in range(4) for j in range(4-i)], 1), (13, 15))
show('seven points of a 3 x 3 square grid (without two corners of one side)', 7, lattice([(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 1)], 0), (6, 7))
show('six points of the square lattice', 6, lattice([(0, 0), (0, 1), (1, 0), (1, 1), (1, 2), (2, 1)], 0), (5, 6))
show('3 x 3 rhombus of the triangular lattice without a sharp corner', 8, lattice([(i, j) for i in range(3) for j in range(3) if (i, j) != (2, 2)], 1), (9, 10))
print('ALL OK' if ok else 'NOT OK'); raise SystemExit(not ok)
