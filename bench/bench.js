// Compare quickhull and the randomized incremental algorithm across point
// distributions, and report how often the floating point filter decided the
// predicate without falling back to exact arithmetic.
import { convexHull, generate, predicateStats, resetPredicateStats } from '../src/index.js';

const sizes = (process.argv[2] ?? '1000,10000,50000').split(',').map(Number);
const kinds = ['ball', 'sphere', 'gaussian', 'boxSurface', 'nearPlane'];

function time(fn) {
  resetPredicateStats();
  const t0 = performance.now();
  const r = fn();
  return { r, ms: performance.now() - t0, exact: predicateStats.exact, total: predicateStats.exact + predicateStats.filtered };
}

const rows = [];
for (const kind of kinds) {
  for (const n of sizes) {
    const pts = generate(kind, n, 7);
    const q = time(() => convexHull(pts, { algorithm: 'quickhull' }));
    const inc = time(() => convexHull(pts, { algorithm: 'incremental', seed: 7 }));
    const same = JSON.stringify(q.r.faces) === JSON.stringify(inc.r.faces);
    rows.push({
      kind, n,
      vertices: q.r.vertices.length,
      faces: q.r.faces.length,
      'quickhull ms': q.ms.toFixed(1),
      'incremental ms': inc.ms.toFixed(1),
      'exact share': `${((100 * q.exact) / q.total).toFixed(2)}%`,
      agree: same ? 'yes' : 'NO',
    });
  }
}
console.table(rows);
