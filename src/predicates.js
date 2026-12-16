// Exact geometric predicates on IEEE 754 doubles.
//
// Every predicate first evaluates in floating point and compares the result
// against a forward error bound (Shewchuk's "A" bounds). Only when the float
// answer is not certified does it fall back to exact BigInt arithmetic, where
// each double is decomposed into mantissa * 2^exponent and all inputs of one
// call are scaled to a common exponent. The fallback is exact for every finite
// double, including subnormals, so the sign returned is always the true sign.

const EPS = 2 ** -53;
const O3D_BOUND = (7 + 56 * EPS) * EPS;
const O2D_BOUND = (3 + 16 * EPS) * EPS;
// Below this magnitude intermediate products may underflow and the float
// bound is no longer trustworthy, so we go straight to the exact path.
const TINY = 1e-280;

/** Counters so benchmarks can show how often the filter succeeds. */
export const predicateStats = { filtered: 0, exact: 0 };

export function resetPredicateStats() {
  predicateStats.filtered = 0;
  predicateStats.exact = 0;
}

const f64 = new Float64Array(1);
const u64 = new BigUint64Array(f64.buffer);

/** Split a finite double into [mantissa BigInt, exponent] with x = m * 2^e. */
export function decompose(x) {
  if (x === 0) return [0n, 0];
  f64[0] = x;
  const bits = u64[0];
  const negative = bits >> 63n === 1n;
  const biased = Number((bits >> 52n) & 0x7ffn);
  const frac = bits & 0xfffffffffffffn;
  let m;
  let e;
  if (biased === 0) {
    m = frac;
    e = -1074;
  } else {
    m = frac | (1n << 52n);
    e = biased - 1075;
  }
  return [negative ? -m : m, e];
}

/** Scale a list of doubles to BigInts sharing one power of two. */
function toCommonIntegers(values) {
  const parts = values.map(decompose);
  let minE = Infinity;
  for (const [m, e] of parts) if (m !== 0n && e < minE) minE = e;
  if (minE === Infinity) minE = 0;
  return parts.map(([m, e]) => (m === 0n ? 0n : m << BigInt(e - minE)));
}

function bigSign(v) {
  return v > 0n ? 1 : v < 0n ? -1 : 0;
}

/**
 * Sign of the triple product ((b - a) x (c - a)) . (p - a).
 * Positive when p lies on the side the normal of triangle (a, b, c) points to,
 * that is, when a, b, c appear counterclockwise as seen from p.
 */
export function orient3d(a, b, c, p) {
  const bax = b[0] - a[0], bay = b[1] - a[1], baz = b[2] - a[2];
  const cax = c[0] - a[0], cay = c[1] - a[1], caz = c[2] - a[2];
  const pax = p[0] - a[0], pay = p[1] - a[1], paz = p[2] - a[2];

  const t1 = cay * paz, t2 = caz * pay;
  const t3 = caz * pax, t4 = cax * paz;
  const t5 = cax * pay, t6 = cay * pax;
  const det = bax * (t1 - t2) + bay * (t3 - t4) + baz * (t5 - t6);
  const permanent =
    (Math.abs(t1) + Math.abs(t2)) * Math.abs(bax) +
    (Math.abs(t3) + Math.abs(t4)) * Math.abs(bay) +
    (Math.abs(t5) + Math.abs(t6)) * Math.abs(baz);
  const bound = O3D_BOUND * permanent;
  if (Number.isFinite(det) && Number.isFinite(permanent) && permanent > TINY) {
    if (det > bound || -det > bound) {
      predicateStats.filtered++;
      return det > 0 ? 1 : -1;
    }
  }
  predicateStats.exact++;
  return orient3dExact(a, b, c, p);
}

export function orient3dExact(a, b, c, p) {
  const [ax, ay, az, bx, by, bz, cx, cy, cz, px, py, pz] = toCommonIntegers([
    a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], p[0], p[1], p[2],
  ]);
  const ux = bx - ax, uy = by - ay, uz = bz - az;
  const vx = cx - ax, vy = cy - ay, vz = cz - az;
  const wx = px - ax, wy = py - ay, wz = pz - az;
  const det = ux * (vy * wz - vz * wy) + uy * (vz * wx - vx * wz) + uz * (vx * wy - vy * wx);
  return bigSign(det);
}

/** Sign of (b - a) x (c - a) in the plane: positive for a left turn. */
export function orient2d(a, b, c) {
  const detLeft = (b[0] - a[0]) * (c[1] - a[1]);
  const detRight = (b[1] - a[1]) * (c[0] - a[0]);
  const det = detLeft - detRight;
  const sum = Math.abs(detLeft) + Math.abs(detRight);
  if (Number.isFinite(det) && Number.isFinite(sum) && sum > TINY) {
    const bound = O2D_BOUND * sum;
    if (det > bound || -det > bound) {
      predicateStats.filtered++;
      return det > 0 ? 1 : -1;
    }
  }
  predicateStats.exact++;
  return orient2dExact(a, b, c);
}

export function orient2dExact(a, b, c) {
  const [ax, ay, bx, by, cx, cy] = toCommonIntegers([a[0], a[1], b[0], b[1], c[0], c[1]]);
  return bigSign((bx - ax) * (cy - ay) - (by - ay) * (cx - ax));
}

/** Project a 3D point by dropping one axis (0, 1 or 2). */
export function project(p, dropAxis) {
  if (dropAxis === 0) return [p[1], p[2]];
  if (dropAxis === 1) return [p[2], p[0]];
  return [p[0], p[1]];
}

/** True when the three points are exactly collinear (or coincide). */
export function collinear3(a, b, c) {
  return (
    orient2d(project(a, 0), project(b, 0), project(c, 0)) === 0 &&
    orient2d(project(a, 1), project(b, 1), project(c, 1)) === 0 &&
    orient2d(project(a, 2), project(b, 2), project(c, 2)) === 0
  );
}

/**
 * Sign of orientation of a, b, c inside their common plane, measured with
 * respect to a fixed reference normal. Requires the plane to be non-vertical
 * with respect to dropAxis. The cyclic choice in project() keeps the
 * projection orientation-preserving: sign = sign(normal[dropAxis]) * result.
 */
export function orientInPlane(a, b, c, dropAxis, normalSign) {
  return normalSign * orient2d(project(a, dropAxis), project(b, dropAxis), project(c, dropAxis));
}
