// Exact 3D convex hulls: quickhull, randomized incremental with a conflict
// graph, and a brute force oracle. All combinatorial decisions go through the
// exact predicates in predicates.js, so the output is the true convex hull of
// the input doubles, degeneracies included.

import { orient3d, orient2d, collinear3, project } from './predicates.js';

// ---------------------------------------------------------------------------
// Input handling

function validatePoints(points) {
  if (!Array.isArray(points)) throw new TypeError('points must be an array');
  points.forEach((p, i) => {
    if (!Array.isArray(p) && !(ArrayBuffer.isView(p) && p.length !== undefined)) {
      throw new TypeError(`point ${i} is not an array`);
    }
    if (p.length !== 3) throw new TypeError(`point ${i} must have 3 coordinates`);
    for (const v of p) {
      if (typeof v !== 'number' || !Number.isFinite(v)) {
        throw new RangeError(`point ${i} has a non finite coordinate`);
      }
    }
  });
}

/** Indices of the first occurrence of every distinct point. */
export function uniqueIndices(points) {
  const seen = new Map();
  const out = [];
  points.forEach((p, i) => {
    // +0 and -0 are the same point.
    const key = `${p[0] + 0},${p[1] + 0},${p[2] + 0}`;
    if (!seen.has(key)) {
      seen.set(key, i);
      out.push(i);
    }
  });
  return out;
}

function lexCompare(a, b) {
  return a[0] - b[0] || a[1] - b[1] || a[2] - b[2];
}

function sub(a, b) {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}
function cross(u, v) {
  return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
}
function dot(u, v) {
  return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
}

/** Seeded PRNG (mulberry32) so incremental runs are reproducible. */
export function rng(seed) {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = s;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// ---------------------------------------------------------------------------
// Initial simplex and lower dimensional cases

/**
 * Find four affinely independent points. Float scores pick good candidates,
 * the exact predicates confirm them, and a linear exact scan is the fallback
 * so that a misleading float score can never cause a wrong dimension.
 */
function initialSimplex(points, ids) {
  const P = (i) => points[i];
  let i0 = ids[0];
  for (const i of ids) if (lexCompare(P(i), P(i0)) < 0) i0 = i;
  if (ids.length === 1) return { dimension: 0, simplex: [i0] };

  let i1 = -1, best = -1;
  for (const i of ids) {
    if (i === i0) continue;
    const d = sub(P(i), P(i0));
    const s = dot(d, d);
    if (s > best) { best = s; i1 = i; }
  }

  let i2 = -1; best = -1;
  const e01 = sub(P(i1), P(i0));
  for (const i of ids) {
    const c = cross(e01, sub(P(i), P(i0)));
    const s = dot(c, c);
    if (s > best) { best = s; i2 = i; }
  }
  if (collinear3(P(i0), P(i1), P(i2))) {
    i2 = ids.find((i) => !collinear3(P(i0), P(i1), P(i)));
    if (i2 === undefined) return { dimension: 1, simplex: [i0, i1] };
  }

  let i3 = -1; best = -1;
  const n = cross(e01, sub(P(i2), P(i0)));
  for (const i of ids) {
    const s = Math.abs(dot(n, sub(P(i), P(i0))));
    if (s > best) { best = s; i3 = i; }
  }
  if (orient3d(P(i0), P(i1), P(i2), P(i3)) === 0) {
    i3 = ids.find((i) => orient3d(P(i0), P(i1), P(i2), P(i)) !== 0);
    if (i3 === undefined) return { dimension: 2, simplex: [i0, i1, i2] };
  }
  return { dimension: 3, simplex: [i0, i1, i2, i3] };
}

/** Axis whose projection keeps the plane through a, b, c non degenerate. */
function planeAxis(a, b, c) {
  for (let axis = 2; axis >= 0; axis--) {
    const s = orient2d(project(a, axis), project(b, axis), project(c, axis));
    if (s !== 0) return { axis, sign: s };
  }
  throw new Error('points are collinear');
}

/** Exact 2D hull of coplanar points, CCW around the normal of the simplex. */
function planarHull(points, ids, simplex) {
  const [a, b, c] = simplex.map((i) => points[i]);
  const { axis } = planeAxis(a, b, c);
  const proj = new Map(ids.map((i) => [i, project(points[i], axis)]));
  const sorted = [...ids].sort((i, j) => {
    const p = proj.get(i), q = proj.get(j);
    return p[0] - q[0] || p[1] - q[1];
  });
  const half = (list) => {
    const h = [];
    for (const i of list) {
      while (h.length >= 2 && orient2d(proj.get(h[h.length - 2]), proj.get(h[h.length - 1]), proj.get(i)) <= 0) h.pop();
      h.push(i);
    }
    h.pop();
    return h;
  };
  // Monotone chain gives CCW in the projected plane, i.e. CCW around the
  // plane normal oriented so its component on the dropped axis is positive.
  // That makes the orientation a property of the plane, not of the input.
  const poly = [...half(sorted), ...half([...sorted].reverse())];
  const m = poly.indexOf(Math.min(...poly));
  return [...poly.slice(m), ...poly.slice(0, m)];
}

function polygonArea(points, poly) {
  let s = [0, 0, 0];
  const o = points[poly[0]];
  for (let k = 1; k + 1 < poly.length; k++) {
    const c = cross(sub(points[poly[k]], o), sub(points[poly[k + 1]], o));
    s = [s[0] + c[0], s[1] + c[1], s[2] + c[2]];
  }
  return Math.hypot(...s) / 2;
}

// ---------------------------------------------------------------------------
// Shared facet bookkeeping

class Face {
  constructor(points, a, b, c) {
    this.v = [a, b, c];
    this.nb = [null, null, null];
    this.dead = false;
    this.mark = 0;
    this.visible = false;
    const pa = points[a];
    this.origin = pa;
    this.normal = cross(sub(points[b], pa), sub(points[c], pa));
  }
  /** Exact side test: +1 when p is strictly outside this face. */
  side(points, p) {
    return orient3d(points[this.v[0]], points[this.v[1]], points[this.v[2]], p);
  }
  /** Float distance surrogate, only used to choose good eye points. */
  height(p) {
    return dot(this.normal, sub(p, this.origin));
  }
}

const edgeKey = (a, b) => `${a},${b}`;

/** Link neighbour pointers of a closed set of faces through their edges. */
function linkFaces(faces) {
  const map = new Map();
  for (const f of faces) for (let i = 0; i < 3; i++) map.set(edgeKey(f.v[i], f.v[(i + 1) % 3]), f);
  for (const f of faces) {
    for (let i = 0; i < 3; i++) {
      const g = map.get(edgeKey(f.v[(i + 1) % 3], f.v[i]));
      if (!g) throw new Error('open surface while linking faces');
      f.nb[i] = g;
    }
  }
}

function tetrahedron(points, [a, b, c, d]) {
  // Make (a, b, c) face away from d.
  if (orient3d(points[a], points[b], points[c], points[d]) > 0) [b, c] = [c, b];
  const faces = [
    new Face(points, a, b, c),
    new Face(points, a, c, d),
    new Face(points, a, d, b),
    new Face(points, b, d, c),
  ];
  linkFaces(faces);
  return faces;
}

/**
 * Collect the faces visible from p (strictly) starting at a visible face, and
 * the horizon: directed edges (u, v) of visible faces whose neighbour is not
 * visible. Visibility from a point outside a convex polytope is a connected
 * set of faces, so a flood fill finds all of it.
 */
function visibleRegion(points, start, p, stamp) {
  const visible = [start];
  const horizon = [];
  start.mark = stamp;
  start.visible = true;
  for (let k = 0; k < visible.length; k++) {
    const f = visible[k];
    for (let i = 0; i < 3; i++) {
      const g = f.nb[i];
      if (g.mark !== stamp) {
        g.mark = stamp;
        g.visible = g.side(points, p) > 0;
        if (g.visible) visible.push(g);
      }
      if (!g.visible) horizon.push({ u: f.v[i], v: f.v[(i + 1) % 3], outer: g, inner: f });
    }
  }
  return { visible, horizon };
}

/** Build the cone of new faces from eye over the horizon and link it in. */
function buildCone(points, horizon, eye) {
  const created = [];
  const byStart = new Map();
  for (const h of horizon) {
    const f = new Face(points, h.u, h.v, eye);
    f.nb[0] = h.outer;
    const j = h.outer.nb.indexOf(h.inner);
    h.outer.nb[j] = f;
    byStart.set(h.u, f);
    created.push(f);
  }
  for (const f of created) {
    // Edge 1 is v -> eye: its twin eye -> v lives in the face starting at v.
    f.nb[1] = byStart.get(f.v[1]);
    // Edge 2 is eye -> u: its twin u -> eye lives in the face ending at u.
    f.nb[2] = null;
  }
  for (const f of created) f.nb[1].nb[2] = f;
  for (const f of created) if (!f.nb[1] || !f.nb[2]) throw new Error('horizon is not a simple cycle');
  return created;
}

// ---------------------------------------------------------------------------
// Quickhull

function quickhull(points, ids, simplex) {
  const faces = tetrahedron(points, simplex);
  const inSimplex = new Set(simplex);
  for (const f of faces) f.outside = [];
  for (const i of ids) {
    if (inSimplex.has(i)) continue;
    for (const f of faces) {
      if (f.side(points, points[i]) > 0) { f.outside.push(i); break; }
    }
  }
  const all = [...faces];
  const work = faces.filter((f) => f.outside.length);
  let stamp = 0;
  let steps = 0;
  while (work.length) {
    const f = work.pop();
    if (f.dead || f.outside.length === 0) continue;
    let eye = f.outside[0], best = -Infinity;
    for (const i of f.outside) {
      const h = f.height(points[i]);
      if (h > best) { best = h; eye = i; }
    }
    const p = points[eye];
    const { visible, horizon } = visibleRegion(points, f, p, ++stamp);
    const created = buildCone(points, horizon, eye);
    for (const g of created) g.outside = [];
    for (const g of visible) {
      g.dead = true;
      for (const i of g.outside) {
        if (i === eye) continue;
        for (const h of created) {
          if (h.side(points, points[i]) > 0) { h.outside.push(i); break; }
        }
      }
      g.outside = null;
    }
    for (const g of created) {
      all.push(g);
      if (g.outside.length) work.push(g);
    }
    steps++;
  }
  return { faces: all.filter((g) => !g.dead), steps };
}

// ---------------------------------------------------------------------------
// Randomized incremental construction with a conflict graph

function incremental(points, ids, simplex, seed) {
  const faces = tetrahedron(points, simplex);
  const inSimplex = new Set(simplex);
  const order = ids.filter((i) => !inSimplex.has(i));
  const rand = rng(seed);
  for (let k = order.length - 1; k > 0; k--) {
    const j = Math.floor(rand() * (k + 1));
    [order[k], order[j]] = [order[j], order[k]];
  }
  const conflicts = new Map(); // point -> Set of faces it sees
  for (const f of faces) f.conf = [];
  for (const i of order) {
    const set = new Set();
    for (const f of faces) {
      if (f.side(points, points[i]) > 0) { set.add(f); f.conf.push(i); }
    }
    conflicts.set(i, set);
  }
  const all = [...faces];
  let stamp = 0;
  let inserted = 0;
  const seenStamp = new Map();
  let candStamp = 0;
  for (const p of order) {
    const set = conflicts.get(p);
    conflicts.delete(p);
    if (set.size === 0) continue;
    const start = set.values().next().value;
    const { visible, horizon } = visibleRegion(points, start, points[p], ++stamp);
    const created = buildCone(points, horizon, p);
    for (let k = 0; k < created.length; k++) {
      const f = created[k];
      const { inner, outer } = horizon[k];
      f.conf = [];
      candStamp++;
      // Clarkson-Shor: anything beyond the new face was beyond one of the two
      // faces that met at its horizon edge.
      for (const list of [inner.conf, outer.conf]) {
        for (const q of list) {
          if (q === p || seenStamp.get(q) === candStamp || !conflicts.has(q)) continue;
          seenStamp.set(q, candStamp);
          if (f.side(points, points[q]) > 0) { f.conf.push(q); conflicts.get(q).add(f); }
        }
      }
    }
    for (const g of visible) {
      g.dead = true;
      for (const q of g.conf) conflicts.get(q)?.delete(g);
      g.conf = null;
    }
    for (const g of created) all.push(g);
    inserted++;
  }
  return { faces: all.filter((g) => !g.dead), steps: inserted };
}

// ---------------------------------------------------------------------------
// Post processing: polygonal faces, extreme vertices, measures

function mergeCoplanar(points, faces) {
  const index = new Map(faces.map((f, k) => [f, k]));
  const parent = faces.map((_, k) => k);
  const find = (x) => {
    while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; }
    return x;
  };
  faces.forEach((f, k) => {
    for (let i = 0; i < 3; i++) {
      const g = f.nb[i];
      const kg = index.get(g);
      if (kg < k) continue;
      const apex = g.v.find((x) => x !== f.v[i] && x !== f.v[(i + 1) % 3]);
      if (f.side(points, points[apex]) === 0) parent[find(kg)] = find(k);
    }
  });
  const groups = new Map();
  faces.forEach((f, k) => {
    const r = find(k);
    if (!groups.has(r)) groups.set(r, []);
    groups.get(r).push(f);
  });
  const polygons = [];
  for (const group of groups.values()) {
    const directed = new Set();
    for (const f of group) for (let i = 0; i < 3; i++) directed.add(edgeKey(f.v[i], f.v[(i + 1) % 3]));
    const next = new Map();
    for (const f of group) {
      for (let i = 0; i < 3; i++) {
        const a = f.v[i], b = f.v[(i + 1) % 3];
        if (!directed.has(edgeKey(b, a))) next.set(a, b);
      }
    }
    const start = next.keys().next().value;
    const loop = [start];
    for (let cur = next.get(start); cur !== start; cur = next.get(cur)) {
      loop.push(cur);
      if (loop.length > next.size) throw new Error('face boundary is not a single loop');
    }
    if (loop.length !== next.size) throw new Error('face boundary is not a single loop');
    // Keep only corners: drop points lying on a straight run of the boundary.
    const corners = loop.filter((q, k) => {
      const prev = loop[(k + loop.length - 1) % loop.length];
      const nxt = loop[(k + 1) % loop.length];
      return !collinear3(points[prev], points[q], points[nxt]);
    });
    polygons.push(corners);
  }
  // Deterministic output: rotate each polygon to start at its smallest index.
  for (const poly of polygons) {
    const m = poly.indexOf(Math.min(...poly));
    poly.push(...poly.splice(0, m));
  }
  polygons.sort((a, b) => a[0] - b[0] || a[1] - b[1] || a[2] - b[2]);
  return polygons;
}

function measures(points, triangles) {
  const o = points[triangles[0][0]];
  let vol6 = 0, area2 = 0;
  const c = [0, 0, 0];
  for (const [a, b, d] of triangles) {
    const pa = points[a], pb = points[b], pd = points[d];
    const det = dot(sub(pa, o), cross(sub(pb, o), sub(pd, o)));
    vol6 += det;
    for (let k = 0; k < 3; k++) c[k] += det * (o[k] + pa[k] + pb[k] + pd[k]);
    const n = cross(sub(pb, pa), sub(pd, pa));
    area2 += Math.hypot(n[0], n[1], n[2]);
  }
  return {
    volume: vol6 / 6,
    area: area2 / 2,
    centroid: c.map((x) => x / (4 * vol6)),
  };
}

// ---------------------------------------------------------------------------
// Public API

export const ALGORITHMS = ['quickhull', 'incremental', 'brute'];

/**
 * Compute the convex hull of an array of [x, y, z] points.
 *
 * Returns { dimension, vertices, faces, triangles, volume, area, centroid, ... }
 * where indices refer to the input array. `vertices` are the extreme points,
 * `faces` the true polygonal faces (CCW seen from outside, corners only) and
 * `triangles` an outward oriented triangulation of the surface.
 */
export function convexHull(points, { algorithm = 'quickhull', seed = 1 } = {}) {
  validatePoints(points);
  if (!ALGORITHMS.includes(algorithm)) throw new RangeError(`unknown algorithm ${algorithm}`);
  const ids = uniqueIndices(points);
  const base = { algorithm, inputPoints: points.length, uniquePoints: ids.length };
  if (ids.length === 0) {
    return { ...base, dimension: -1, vertices: [], faces: [], triangles: [], volume: 0, area: 0, centroid: null };
  }
  const { dimension, simplex } = initialSimplex(points, ids);
  if (dimension === 0) {
    return { ...base, dimension, vertices: [simplex[0]], faces: [], triangles: [], volume: 0, area: 0, centroid: [...points[simplex[0]]] };
  }
  if (dimension === 1) {
    let lo = ids[0], hi = ids[0];
    for (const i of ids) {
      if (lexCompare(points[i], points[lo]) < 0) lo = i;
      if (lexCompare(points[i], points[hi]) > 0) hi = i;
    }
    const mid = [0, 1, 2].map((k) => (points[lo][k] + points[hi][k]) / 2);
    return { ...base, dimension, vertices: [lo, hi].sort((a, b) => a - b), faces: [], triangles: [], volume: 0, area: 0, centroid: mid };
  }
  if (dimension === 2) {
    const poly = planarHull(points, ids, simplex);
    const triangles = [];
    for (let k = 1; k + 1 < poly.length; k++) triangles.push([poly[0], poly[k], poly[k + 1]]);
    const centroid = [0, 1, 2].map((k) => poly.reduce((s, i) => s + points[i][k], 0) / poly.length);
    return {
      ...base, dimension, vertices: [...poly].sort((a, b) => a - b), faces: [poly], triangles,
      volume: 0, area: polygonArea(points, poly), centroid,
    };
  }

  if (algorithm === 'brute') {
    const oracle = bruteForceHull(points);
    return { ...base, ...oracle, algorithm };
  }
  const run = algorithm === 'quickhull' ? quickhull(points, ids, simplex) : incremental(points, ids, simplex, seed);
  const faces = mergeCoplanar(points, run.faces);
  const triangles = run.faces.map((f) => [...f.v]);
  const vertices = [...new Set(faces.flat())].sort((a, b) => a - b);
  return { ...base, dimension, vertices, faces, triangles, steps: run.steps, ...measures(points, triangles) };
}

/**
 * O(n^4) reference hull, used as the test oracle. A plane through three
 * non collinear points is a facet plane exactly when no input point lies
 * strictly on both sides. Facet polygons are then the 2D hulls of the points
 * on each plane, found with a brute force "not inside any triangle" test.
 */
export function bruteForceHull(points) {
  validatePoints(points);
  const ids = uniqueIndices(points);
  const P = (i) => points[i];
  const planes = new Map();
  for (let x = 0; x < ids.length; x++) {
    for (let y = x + 1; y < ids.length; y++) {
      for (let z = y + 1; z < ids.length; z++) {
        const a = ids[x], b = ids[y], c = ids[z];
        if (collinear3(P(a), P(b), P(c))) continue;
        let pos = 0, neg = 0;
        const on = [];
        for (const i of ids) {
          const s = orient3d(P(a), P(b), P(c), P(i));
          if (s > 0) pos++;
          else if (s < 0) neg++;
          else on.push(i);
        }
        if (pos && neg) continue;
        if (!pos && !neg) throw new Error('bruteForceHull needs a full dimensional point set');
        const key = on.join(',');
        if (!planes.has(key)) planes.set(key, { on, frame: pos ? [a, c, b] : [a, b, c] });
      }
    }
  }
  const faces = [];
  for (const { on, frame } of planes.values()) faces.push(bruteFacePolygon(points, on, frame));
  for (const poly of faces) {
    const m = poly.indexOf(Math.min(...poly));
    poly.push(...poly.splice(0, m));
  }
  faces.sort((a, b) => a[0] - b[0] || a[1] - b[1] || a[2] - b[2]);
  const vertices = [...new Set(faces.flat())].sort((a, b) => a - b);
  const triangles = [];
  for (const poly of faces) for (let k = 1; k + 1 < poly.length; k++) triangles.push([poly[0], poly[k], poly[k + 1]]);
  return { dimension: 3, vertices, faces, triangles, planes: [...planes.keys()], ...measures(points, triangles) };
}

function between(a, b, q) {
  const lo = lexCompare(a, b) <= 0 ? a : b;
  const hi = lo === a ? b : a;
  return lexCompare(lo, q) <= 0 && lexCompare(q, hi) <= 0;
}

function bruteFacePolygon(points, on, frame) {
  const [fa, fb, fc] = frame.map((i) => points[i]);
  const { axis, sign } = planeAxis(fa, fb, fc);
  const pr = (i) => project(points[i], axis);
  const corners = on.filter((q) => {
    const Q = pr(q);
    const others = on.filter((i) => i !== q);
    for (let x = 0; x < others.length; x++) {
      for (let y = x + 1; y < others.length; y++) {
        const A = pr(others[x]), B = pr(others[y]);
        if (orient2d(A, B, Q) === 0 && between(points[others[x]], points[others[y]], points[q])) return false;
        for (let z = y + 1; z < others.length; z++) {
          const C = pr(others[z]);
          const s1 = orient2d(A, B, Q), s2 = orient2d(B, C, Q), s3 = orient2d(C, A, Q);
          if (orient2d(A, B, C) === 0) continue;
          if ((s1 >= 0 && s2 >= 0 && s3 >= 0) || (s1 <= 0 && s2 <= 0 && s3 <= 0)) return false;
        }
      }
    }
    return true;
  });
  // Order corners CCW as seen from outside: sort around one corner by
  // exact orientation (corners are in convex position, so this is total).
  const o = corners.reduce((m, i) => (lexCompare(points[i], points[m]) < 0 ? i : m), corners[0]);
  const rest = corners.filter((i) => i !== o);
  rest.sort((i, j) => -sign * orient2d(pr(o), pr(i), pr(j)));
  return [o, ...rest];
}

/**
 * Exact point classification against a 3D hull: 'inside', 'boundary' or
 * 'outside'. Lower dimensional hulls classify everything off the hull as
 * outside.
 */
export function classifyPoint(points, hull, q) {
  if (hull.dimension < 3) {
    throw new RangeError('classifyPoint needs a full dimensional hull');
  }
  let onSome = false;
  for (const [a, b, c] of hull.triangles) {
    const s = orient3d(points[a], points[b], points[c], q);
    if (s > 0) return 'outside';
    if (s === 0) onSome = true;
  }
  return onSome ? 'boundary' : 'inside';
}

/** Extreme vertex of the hull in direction d (support mapping). */
export function supportPoint(points, hull, d) {
  let best = -1, bestDot = -Infinity;
  for (const i of hull.vertices) {
    const s = dot(points[i], d);
    if (s > bestDot) { bestDot = s; best = i; }
  }
  return best;
}

/**
 * Independent structural checks. Returns a list of problems (empty when the
 * hull is valid): closed oriented 2-manifold, Euler characteristic 2, every
 * input point on or inside every face plane, no degenerate triangle, and
 * every unique input point that is not a vertex lies inside or on the hull.
 */
export function validateHull(points, hull) {
  const errors = [];
  if (hull.dimension !== 3) return errors;
  const directed = new Map();
  for (const [a, b, c] of hull.triangles) {
    if (collinear3(points[a], points[b], points[c])) errors.push(`degenerate triangle ${a},${b},${c}`);
    for (const [u, v] of [[a, b], [b, c], [c, a]]) {
      const k = edgeKey(u, v);
      directed.set(k, (directed.get(k) || 0) + 1);
    }
  }
  for (const [k, n] of directed) {
    const [u, v] = k.split(',');
    if (n !== 1) errors.push(`edge ${k} used ${n} times`);
    if (!directed.has(edgeKey(v, u))) errors.push(`edge ${k} has no twin`);
  }
  const V = new Set(hull.triangles.flat()).size;
  const E = directed.size / 2;
  const F = hull.triangles.length;
  if (V - E + F !== 2) errors.push(`Euler characteristic ${V - E + F}`);
  for (const i of uniqueIndices(points)) {
    for (const [a, b, c] of hull.triangles) {
      if (orient3d(points[a], points[b], points[c], points[i]) > 0) {
        errors.push(`point ${i} is outside face ${a},${b},${c}`);
        break;
      }
    }
  }
  for (const poly of hull.faces) {
    for (let k = 0; k < poly.length; k++) {
      const p = points[poly[k]], q = points[poly[(k + 1) % poly.length]], r = points[poly[(k + 2) % poly.length]];
      if (collinear3(p, q, r)) errors.push(`face ${poly.join(',')} has a collinear corner`);
    }
  }
  return errors;
}
