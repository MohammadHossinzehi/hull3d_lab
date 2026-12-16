// Seeded point cloud generators, including deliberately degenerate ones.
import { rng } from './hull.js';

function gaussian(rand) {
  let u = 0;
  while (u === 0) u = rand();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rand());
}

export const GENERATORS = {
  /** Uniform in a cube: few points end up on the hull. */
  cube(n, rand) {
    return Array.from({ length: n }, () => [rand() * 2 - 1, rand() * 2 - 1, rand() * 2 - 1]);
  },
  /** Uniform in a ball. */
  ball(n, rand) {
    const out = [];
    while (out.length < n) {
      const p = [rand() * 2 - 1, rand() * 2 - 1, rand() * 2 - 1];
      if (p[0] ** 2 + p[1] ** 2 + p[2] ** 2 <= 1) out.push(p);
    }
    return out;
  },
  /** On a sphere: every point is extreme, the worst case for output size. */
  sphere(n, rand) {
    return Array.from({ length: n }, () => {
      const p = [gaussian(rand), gaussian(rand), gaussian(rand)];
      const r = Math.hypot(...p);
      return p.map((x) => x / r);
    });
  },
  /** Gaussian cloud. */
  gaussian(n, rand) {
    return Array.from({ length: n }, () => [gaussian(rand), gaussian(rand), gaussian(rand)]);
  },
  /**
   * Integer lattice: massive degeneracy (coplanar faces, collinear edges,
   * points in face interiors). The hull is the bounding box.
   */
  grid(n) {
    const k = Math.max(2, Math.round(Math.cbrt(n)));
    const out = [];
    for (let x = 0; x < k; x++) for (let y = 0; y < k; y++) for (let z = 0; z < k; z++) out.push([x, y, z]);
    return out;
  },
  /** Points on the surface of a box, snapped to a coarse lattice. */
  boxSurface(n, rand) {
    const out = [];
    for (let i = 0; i < n; i++) {
      const p = [Math.floor(rand() * 9) - 4, Math.floor(rand() * 9) - 4, Math.floor(rand() * 9) - 4];
      p[Math.floor(rand() * 3)] = rand() < 0.5 ? -4 : 4;
      out.push(p);
    }
    return out;
  },
  /** Cylinder: two planar rings plus random interior points. */
  cylinder(n, rand) {
    const out = [];
    const ring = Math.max(3, Math.floor(n / 4));
    for (let i = 0; i < ring; i++) {
      const t = (2 * Math.PI * i) / ring;
      out.push([Math.cos(t), Math.sin(t), 0], [Math.cos(t), Math.sin(t), 1]);
    }
    while (out.length < n) {
      const r = Math.sqrt(rand()) * 0.99, t = 2 * Math.PI * rand();
      out.push([r * Math.cos(t), r * Math.sin(t), rand()]);
    }
    return out;
  },
  /**
   * Nearly coplanar points: tiny perturbations of a tilted plane. Most float
   * orientation tests here are uncertain, so this stresses the exact path.
   */
  nearPlane(n, rand) {
    return Array.from({ length: n }, () => {
      const x = rand(), y = rand();
      return [x, y, 0.1 * x + 0.3 * y + (rand() - 0.5) * 1e-14];
    });
  },
};

export function generate(kind, n, seed = 1) {
  const g = GENERATORS[kind];
  if (!g) throw new RangeError(`unknown generator ${kind}; try ${Object.keys(GENERATORS).join(', ')}`);
  return g(n, rng(seed));
}
