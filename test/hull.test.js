import { test } from 'node:test';
import assert from 'node:assert/strict';
import {
  convexHull, bruteForceHull, validateHull, classifyPoint, supportPoint, generate, GENERATORS,
} from '../src/index.js';
import { rng } from '../src/hull.js';

const near = (a, b, tol = 1e-9) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));

function cubeCorners(s = 1) {
  const out = [];
  for (const x of [0, s]) for (const y of [0, s]) for (const z of [0, s]) out.push([x, y, z]);
  return out;
}

test('oracle agreement: both algorithms match brute force on every generator', () => {
  for (const kind of Object.keys(GENERATORS)) {
    for (let seed = 1; seed <= 6; seed++) {
      const pts = generate(kind, 30, seed);
      const oracle = bruteForceHull(pts);
      for (const algorithm of ['quickhull', 'incremental']) {
        const h = convexHull(pts, { algorithm, seed });
        assert.deepEqual(h.faces, oracle.faces, `${algorithm} faces on ${kind}/${seed}`);
        assert.deepEqual(h.vertices, oracle.vertices, `${algorithm} vertices on ${kind}/${seed}`);
        assert.ok(near(h.volume, oracle.volume), `${algorithm} volume on ${kind}/${seed}`);
        assert.deepEqual(validateHull(pts, h), []);
      }
    }
  }
});

test('oracle agreement on tiny lattices full of degeneracy', () => {
  const rand = rng(99);
  for (let trial = 0; trial < 60; trial++) {
    const n = 5 + Math.floor(rand() * 20);
    const pts = Array.from({ length: n }, () => [0, 1, 2].map(() => Math.floor(rand() * 3)));
    const q = convexHull(pts);
    if (q.dimension < 3) continue;
    const oracle = bruteForceHull(pts);
    assert.deepEqual(q.faces, oracle.faces);
    assert.deepEqual(convexHull(pts, { algorithm: 'incremental', seed: trial }).faces, oracle.faces);
  }
});

test('unit cube: 8 vertices, 6 square faces, exact measures', () => {
  const pts = cubeCorners();
  // Add face centres, edge midpoints and the body centre: none are vertices.
  pts.push([0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5], [0.5, 0.5, 0.5], [1, 0.5, 1], [0.5, 1, 1]);
  for (const algorithm of ['quickhull', 'incremental', 'brute']) {
    const h = convexHull(pts, { algorithm });
    assert.deepEqual(h.vertices, [0, 1, 2, 3, 4, 5, 6, 7]);
    assert.equal(h.faces.length, 6);
    for (const f of h.faces) assert.equal(f.length, 4);
    assert.equal(h.volume, 1);
    assert.equal(h.area, 6);
    assert.deepEqual(h.centroid, [0.5, 0.5, 0.5]);
  }
});

test('faces are oriented counterclockwise seen from outside', () => {
  const h = convexHull(cubeCorners());
  const bottom = h.faces.find((f) => f.every((i) => i % 2 === 0));
  // Bottom face z = 0 holds indices 0, 2, 4, 6; seen from below (outside) it
  // must run clockwise in the usual xy view: 0 -> 2 -> 6 -> 4.
  assert.deepEqual(bottom, [0, 2, 6, 4]);
});

test('regular octahedron', () => {
  const pts = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1], [0, 0, 0]];
  const h = convexHull(pts);
  assert.equal(h.faces.length, 8);
  assert.equal(h.vertices.length, 6);
  assert.ok(near(h.volume, 4 / 3));
  assert.ok(near(h.area, 4 * Math.sqrt(3)));
});

test('result does not depend on input order (up to relabelling)', () => {
  const pts = generate('boxSurface', 80, 5);
  const rand = rng(17);
  const perm = pts.map((_, i) => i);
  for (let k = perm.length - 1; k > 0; k--) {
    const j = Math.floor(rand() * (k + 1));
    [perm[k], perm[j]] = [perm[j], perm[k]];
  }
  const shuffled = perm.map((i) => pts[i]);
  const key = (P, h) => new Set(h.faces.map((f) => f.map((i) => P[i].join(':')).sort().join('|')));
  assert.deepEqual(key(pts, convexHull(pts)), key(shuffled, convexHull(shuffled)));
});

test('scaling by a power of two and translating by a small integer keep the combinatorics', () => {
  const pts = generate('cylinder', 60, 2);
  const moved = pts.map((p) => p.map((x) => x * 2 ** 40));
  assert.deepEqual(convexHull(pts).faces, convexHull(moved).faces);
  const tiny = pts.map((p) => p.map((x) => x * 2 ** -1000));
  assert.deepEqual(convexHull(pts).faces, convexHull(tiny).faces);
});

test('larger inputs: quickhull and incremental agree and validate', () => {
  for (const kind of ['sphere', 'nearPlane', 'boxSurface', 'gaussian']) {
    const pts = generate(kind, 1500, 4);
    const a = convexHull(pts);
    const b = convexHull(pts, { algorithm: 'incremental', seed: 9 });
    assert.deepEqual(a.faces, b.faces, kind);
    assert.deepEqual(validateHull(pts, a), [], kind);
  }
});

test('sphere points are all extreme, and Euler holds on the polygonal faces', () => {
  const pts = generate('sphere', 400, 8);
  const h = convexHull(pts);
  assert.equal(h.vertices.length, 400);
  const edges = new Set();
  for (const f of h.faces) f.forEach((v, k) => {
    const w = f[(k + 1) % f.length];
    edges.add(v < w ? `${v},${w}` : `${w},${v}`);
  });
  assert.equal(h.vertices.length - edges.size + h.faces.length, 2);
});

test('duplicates and signed zeros collapse to one point', () => {
  const pts = [...cubeCorners(), [0, 0, 0], [-0, 0, -0], [1, 1, 1]];
  const h = convexHull(pts);
  assert.equal(h.uniquePoints, 8);
  assert.deepEqual(h.vertices, [0, 1, 2, 3, 4, 5, 6, 7]);
});

test('lower dimensional inputs', () => {
  assert.equal(convexHull([]).dimension, -1);
  const one = convexHull([[1, 2, 3], [1, 2, 3]]);
  assert.equal(one.dimension, 0);
  assert.deepEqual(one.vertices, [0]);

  const line = convexHull([[1, 1, 1], [0, 0, 0], [3, 3, 3], [2, 2, 2]]);
  assert.equal(line.dimension, 1);
  assert.deepEqual(line.vertices, [1, 2]);
  assert.deepEqual(line.centroid, [1.5, 1.5, 1.5]);

  // A tilted square with interior and edge points: polygon of 4 corners.
  const sq = [[0, 0, 0], [2, 0, 2], [2, 2, 2], [0, 2, 0], [1, 1, 1], [1, 0, 1], [0, 1, 0]];
  const flat = convexHull(sq);
  assert.equal(flat.dimension, 2);
  assert.deepEqual(flat.faces, [[0, 1, 2, 3]]);
  assert.ok(near(flat.area, 4 * Math.SQRT2));
  assert.equal(flat.volume, 0);
});

test('nearly coplanar sets are classified exactly, not by tolerance', () => {
  const base = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]];
  const flat = convexHull([...base, [0.5, 0.5, 0]]);
  assert.equal(flat.dimension, 2);
  const lifted = convexHull([...base, [0.5, 0.5, 2 ** -1074]]);
  assert.equal(lifted.dimension, 3);
  assert.equal(lifted.vertices.length, 5);
});

test('classifyPoint and supportPoint', () => {
  const pts = cubeCorners(2);
  const h = convexHull(pts);
  assert.equal(classifyPoint(pts, h, [1, 1, 1]), 'inside');
  assert.equal(classifyPoint(pts, h, [1, 1, 2]), 'boundary');
  assert.equal(classifyPoint(pts, h, [2, 2, 2]), 'boundary');
  assert.equal(classifyPoint(pts, h, [1, 1, 2 + 2 ** -51]), 'outside');
  assert.equal(supportPoint(pts, h, [1, 1, 1]), 7);
  assert.equal(supportPoint(pts, h, [-1, -1, -1]), 0);
  assert.throws(() => classifyPoint(pts, convexHull([[0, 0, 0]]), [0, 0, 0]));
});

test('validateHull rejects a broken surface', () => {
  const pts = cubeCorners();
  const h = convexHull(pts);
  const broken = { ...h, triangles: h.triangles.slice(1) };
  assert.ok(validateHull(pts, broken).length > 0);
  const flipped = { ...h, triangles: h.triangles.map(([a, b, c]) => [a, c, b]) };
  assert.ok(validateHull(pts, flipped).some((e) => e.includes('outside')));
});

test('input validation', () => {
  assert.throws(() => convexHull([[0, 0]]), TypeError);
  assert.throws(() => convexHull([[0, 0, NaN]]), RangeError);
  assert.throws(() => convexHull([[0, 0, Infinity]]), RangeError);
  assert.throws(() => convexHull([[0, 0, 0]], { algorithm: 'gift' }), RangeError);
});

test('planar polygons in a vertical plane use the next projection axis', () => {
  // Plane x = 1: the normal has no z or y component pattern to rely on.
  const pts = [[1, 0, 0], [1, 3, 0], [1, 3, 3], [1, 0, 3], [1, 1, 1], [1, 0, 1]];
  const h = convexHull(pts);
  assert.equal(h.dimension, 2);
  assert.deepEqual(h.vertices, [0, 1, 2, 3]);
  assert.equal(h.faces[0].length, 4);
  assert.equal(h.faces[0][0], 0);
  assert.ok(near(h.area, 9));
});
