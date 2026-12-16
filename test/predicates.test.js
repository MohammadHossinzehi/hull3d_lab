import { test } from 'node:test';
import assert from 'node:assert/strict';
import {
  orient3d, orient3dExact, orient2d, orient2dExact, decompose, collinear3, predicateStats, resetPredicateStats,
} from '../src/predicates.js';
import { rng } from '../src/hull.js';

test('decompose reconstructs every kind of double exactly', () => {
  const samples = [1, -1, 0.1, 1 / 3, 2 ** -1074, -(2 ** -1074), 2 ** -1022, 1.7976931348623157e308, 123456.789, -5e-324];
  for (const x of samples) {
    const [m, e] = decompose(x);
    assert.ok(m >= -(2n ** 53n) && m <= 2n ** 53n);
    assert.equal(Number(m) * 2 ** e, x);
  }
  assert.deepEqual(decompose(0), [0n, 0]);
});

test('orient3d sign convention: counterclockwise seen from p is positive', () => {
  const a = [0, 0, 0], b = [1, 0, 0], c = [0, 1, 0];
  assert.equal(orient3d(a, b, c, [0, 0, 1]), 1);
  assert.equal(orient3d(a, b, c, [0, 0, -1]), -1);
  assert.equal(orient3d(a, b, c, [5, -7, 0]), 0);
});

test('orient3d is alternating under argument swaps', () => {
  const rand = rng(3);
  for (let k = 0; k < 300; k++) {
    const P = Array.from({ length: 4 }, () => [rand(), rand(), rand()]);
    const s = orient3d(...P);
    assert.equal(orient3d(P[1], P[0], P[2], P[3]), -s);
    assert.equal(orient3d(P[0], P[1], P[3], P[2]), -s);
    assert.equal(orient3d(P[1], P[2], P[0], P[3]), s);
  }
});

test('filtered orient3d always agrees with the exact evaluation near degeneracy', () => {
  const rand = rng(11);
  resetPredicateStats();
  let zeros = 0;
  for (let k = 0; k < 4000; k++) {
    // Three points on a plane plus a fourth nudged by a few ulps off it.
    const a = [rand(), rand(), 0], b = [rand(), rand(), 0], c = [rand(), rand(), 0];
    const x = rand(), y = rand();
    const lift = (u) => [u[0], u[1], 0.3 * u[0] + 0.7 * u[1] + 1e-3];
    const A = lift(a), B = lift(b), C = lift(c);
    const t = Math.floor(rand() * 7) - 3;
    const P = [x, y, 0.3 * x + 0.7 * y + 1e-3 + t * 2 ** -52];
    const s = orient3d(A, B, C, P);
    assert.equal(s, orient3dExact(A, B, C, P));
    if (s === 0) zeros++;
  }
  assert.ok(predicateStats.exact > 0, 'test should exercise the exact path');
  assert.ok(zeros > 0, 'some lifted points should be exactly coplanar');
});

test('orient2d gets the classic float failure cases right', () => {
  // Points on the line y = x, shifted by single ulps: naive evaluation is
  // famously inconsistent here (Kettner et al., "Classroom examples").
  const a = [0.5, 0.5], b = [12, 12], c = [24, 24];
  for (let i = 0; i < 64; i++) {
    for (let j = 0; j < 64; j++) {
      const p = [0.5 + i * 2 ** -53, 0.5 + j * 2 ** -53];
      assert.equal(orient2d(p, b, c), orient2dExact(p, b, c));
    }
  }
  assert.equal(orient2d(a, b, c), 0);
});

test('exact path handles subnormal and huge coordinates', () => {
  const t = 2 ** -1074;
  assert.equal(orient3d([0, 0, 0], [t, 0, 0], [0, t, 0], [0, 0, t]), 1);
  assert.equal(orient3d([0, 0, 0], [t, 0, 0], [0, t, 0], [t, t, 0]), 0);
  const H = 1e308;
  assert.equal(orient3d([-H, -H, -H], [H, -H, -H], [-H, H, -H], [0, 0, H]), 1);
  assert.equal(orient2d([-H, -H], [H, H], [H, -H]), -1);
});

test('collinear3 is exact', () => {
  assert.equal(collinear3([0, 0, 0], [1, 2, 3], [2, 4, 6]), true);
  assert.equal(collinear3([0, 0, 0], [1, 2, 3], [2, 4, 6 + 2 ** -50]), false);
  assert.equal(collinear3([0.1, 0.2, 0.3], [0.1, 0.2, 0.3], [9, 9, 9]), true);
});

test('stats count each predicate exactly once', () => {
  resetPredicateStats();
  orient3d([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]);
  orient3d([0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]);
  assert.equal(predicateStats.filtered + predicateStats.exact, 2);
  assert.equal(predicateStats.exact, 1);
});
