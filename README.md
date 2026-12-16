# hull3d_lab

Exact 3D convex hulls in zero dependency JavaScript. Two production algorithms (quickhull and randomized incremental construction with a conflict graph), one brute force oracle, and a set of predicates that never get the sign wrong, so the hull you get back is the true convex hull of the doubles you passed in. Not an approximation with an epsilon you have to tune.

```
$ node bin/hull3d.js gen nearPlane 5000 --seed 3 > cloud.xyz
$ node bin/hull3d.js hull cloud.xyz --validate
points      5000 (5000 distinct)
dimension   3
vertices    105
faces       206 polygons, 206 triangles
volume      9.849517464296569e-15
algorithm   quickhull in 50.18 ms
predicates  1057907 filtered, 22158 exact
validation  ok
```

That cloud is 5000 points within 1e-14 of a tilted plane. The hull is a sliver with a volume of about 1e-14, and every orientation decision near the plane is a coin flip in plain floating point.

## Why this exists

Convex hulls show up everywhere: collision detection (GJK and SAT both start from one), bounding volumes, mesh repair, point cloud cleanup, computing the feasible region of a small linear system. The textbook algorithms are short. The trouble is that they are written for real numbers, and the first time you feed them lattice points, scanned surfaces or nearly flat data they produce faces that point inward, edges used three times, or they just throw because the horizon is no longer a cycle.

I wanted to see what it takes to make the textbook algorithm actually correct on every input, and to prove it with tests that do not trust the code under test. The answer turned out to be: exact predicates, a clear rule for what "outside" means, and an oracle.

To make the point concrete, I swapped the predicates for naive floating point and ran quickhull on 20 near plane clouds (200 and 2000 points, seeds 1 to 10). **5 runs crashed and 12 returned a hull that fails validation. Only 3 of 20 were right.** With the exact predicates all 20 pass.

## What it does

* `convexHull(points, { algorithm, seed })` returns:
  * `vertices`: indices of the extreme points only. A point in the middle of a face or edge is never reported.
  * `faces`: the true polygonal faces (a cube has 6 squares, not 12 triangles), counterclockwise seen from outside, with collinear boundary points removed.
  * `triangles`: an outward oriented triangulation of the surface, ready for rendering or STL.
  * `volume`, `area`, `centroid`, plus `dimension`.
* Degenerate input is a first class case. Empty input, one point, duplicates (including `0` and `-0`), collinear sets and coplanar sets return a hull of dimension 0, 1 or 2 with a sensible answer (segment endpoints, or the planar polygon with its area).
* `classifyPoint` answers inside, boundary or outside exactly. `supportPoint` gives the extreme vertex in a direction, the building block for GJK.
* `validateHull` runs independent structural checks: closed oriented 2 manifold, Euler characteristic, every input point on or inside every face, no degenerate triangles, no collinear face corners.
* OBJ (polygonal faces) and ASCII STL export, XYZ and OBJ import, a CLI, a benchmark and an interactive browser demo.

## Running it

Requires Node 18 or newer. There is nothing to install.

```bash
npm test                     # 29 tests, about 3 seconds
npm run bench                # quickhull vs incremental on five distributions

node bin/hull3d.js gen sphere 2000 > sphere.xyz
node bin/hull3d.js hull sphere.xyz --obj hull.obj --stl hull.stl
node bin/hull3d.js hull sphere.xyz --algo incremental --json
node bin/hull3d.js --help
```

Library use:

```js
import { convexHull, classifyPoint } from './src/index.js';

const pts = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.2, 0.2, 0.2]];
const hull = convexHull(pts);
hull.vertices;                               // [0, 1, 2, 3]
hull.volume;                                 // 0.16666666666666666
classifyPoint(pts, hull, [0.1, 0.1, 0.1]);   // 'inside'
```

Demo: run `npm run demo` (or any static server) from the repo root and open `http://localhost:8000/demo/`. Pick a point cloud, compute, drag to rotate. The panel shows how many predicate calls needed the exact path.

## How it works

### Exact predicates with a float filter

Everything combinatorial reduces to two questions: which side of a plane is a point on (`orient3d`), and which way does a 2D turn go (`orient2d`). Each predicate first computes the determinant in doubles along with Shewchuk's forward error bound. If the result clears the bound, its sign is certified and we return. Otherwise every coordinate is split into an integer mantissa and a power of two, all coordinates of the call are shifted to a common exponent, and the determinant is computed in BigInt. That path is exact for every finite double, subnormals and 1e308 included.

The filter decides essentially every call on random data (0 exact calls out of about 30k for 2000 points in a ball). On the lattice and near plane clouds 5 to 27 percent of calls fall through to BigInt, which is exactly where a float only implementation would have been guessing.

### Strict visibility

A face is visible from a point only when the point is strictly outside it. Points on a face plane never cause a face to be replaced. With exact signs this one rule is enough to keep everything well formed:

* the set of visible faces is connected, so a flood fill finds it;
* the horizon is a simple cycle, and no new face can be degenerate (a point collinear with a horizon edge would lie on the plane of the visible face, contradicting strict visibility);
* coplanar triangles are allowed, and are merged into polygons afterwards by union find across shared edges whose neighbours are exactly coplanar.

### Quickhull

Each face keeps an outside set. The farthest point (by a float height, which only affects speed, never correctness) becomes the eye; the visible region is replaced by a cone of new faces over the horizon; orphaned points are reassigned to the new faces or dropped. Dropping is safe: if a point was strictly above a visible face and is not strictly above any new face, it is inside the new hull. The proof is short. The new faces bound the cone from the eye over the old hull, so the point lies on a segment from the eye to an old hull point, and that segment cannot leave the open halfspace above the visible face. The code comments have it in more detail.

### Randomized incremental with a conflict graph

Points are inserted in seeded random order. Each face stores the uninserted points that see it, and each point stores the faces it sees, so a point knows its visible region without searching. For a new face over horizon edge uv, the only candidates are points that saw one of the two faces meeting at uv (the Clarkson and Shor rule). With strict visibility this is still exact: the region seen by neither face is the tangent cone of the old hull at uv, and that cone lies inside the new face's halfspace. Expected running time is O(n log n).

### The oracle

`bruteForceHull` is O(n^4) and shares no logic with the fast paths. A plane through three non collinear input points is a facet plane exactly when no input point lies strictly on both sides of it. The face polygon is then the set of points on that plane that are not inside any triangle (or on any segment) formed by the others, sorted around a corner. It is slow and obviously correct, which is the point.

## Testing

The suite does not check outputs against numbers I wrote down by hand where it can avoid it. Instead:

* **Oracle agreement.** Both algorithms must return exactly the same faces and vertices as the brute force hull on every generator (uniform cube and ball, sphere, gaussian, integer grid, box surface on a lattice, cylinder, near plane) across several seeds, plus 60 random tiny lattices packed with coplanar and collinear points.
* **Cross agreement at scale.** Quickhull and incremental must agree face for face on 1500 point clouds, and the benchmark checks it again up to 50,000 points.
* **Invariances.** Shuffling the input gives the same hull up to relabelling. Scaling by 2^40 or 2^-1000 (exact in floating point) gives identical combinatorics, which also exercises subnormal coordinates.
* **Known solids.** Cube with face centres and edge midpoints (exactly 8 vertices, 6 squares, volume 1, area 6), octahedron, a sphere where every point must be extreme and V minus E plus F equals 2 on the polygonal faces.
* **Predicates.** Filtered result equals the BigInt result on thousands of near degenerate cases, including the classic ulp grid example from Kettner and colleagues where naive orientation is inconsistent; antisymmetry under argument swaps; subnormal and 1e308 inputs.
* **Negative tests.** `validateHull` must reject a surface with a missing triangle and one with flipped orientation.
* **CLI end to end.** Generate, compute, validate, export, and a bad path exits with status 2.

## Benchmarks

`npm run bench` on Node 22, seed 7 (times in ms; your numbers will differ):

| cloud | n | hull vertices | quickhull | incremental | exact calls |
|---|---:|---:|---:|---:|---:|
| ball | 50,000 | 997 | 143 | 784 | 0% |
| sphere | 50,000 | 50,000 | 992 | 5973 | 0% |
| gaussian | 50,000 | 64 | 71 | 383 | 0% |
| box surface | 50,000 | 8 | 12 | 14 | 27% |
| near plane | 50,000 | 169 | 138 | 1354 | 5% |

Quickhull wins everywhere here because it discards interior points early and touches each one a handful of times, while the conflict graph keeps Sets per point and per face. The incremental version earns its place as a second, structurally different implementation that the tests can compare against, and its expected bounds do not depend on the input distribution.

## Design decisions and limits

* **Input is doubles, output is indices.** No coordinates are ever created, so no rounding enters the combinatorics. Volume, area and centroid are computed in floating point from the exact structure and carry ordinary rounding error.
* **Faces, not just triangles.** Many libraries return a triangulation where coplanar regions are split arbitrarily and points in face interiors show up as vertices. Here `vertices` and `faces` are canonical (sorted, rotated to start at the smallest index), which is what made exact oracle comparison possible.
* **Planar results** are oriented counterclockwise around the plane normal whose last nonzero component is positive, so the orientation depends on the plane and not on input order.
* **Memory.** The incremental algorithm stores conflict Sets and is the heavier of the two. For very large inputs use quickhull.
* **Not included:** higher dimensions, weighted or dynamic hulls, and a binary STL writer.

## Layout

```
src/predicates.js   orient3d, orient2d, collinear3: float filter plus BigInt fallback
src/hull.js         quickhull, incremental, brute force oracle, face merging, queries, validation
src/io.js           XYZ and OBJ readers, OBJ and STL writers
src/generate.js     seeded point clouds, several deliberately degenerate
bin/hull3d.js       command line interface
bench/bench.js      timing and exact path share
demo/index.html     interactive viewer (canvas, no libraries)
test/               node:test suites
```

## License

MIT
