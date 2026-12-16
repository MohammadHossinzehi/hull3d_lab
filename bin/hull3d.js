#!/usr/bin/env node
// hull3d: exact 3D convex hulls from the command line.
import { readFileSync, writeFileSync } from 'node:fs';
import {
  convexHull, validateHull, parseXYZ, parseOBJVertices, toOBJ, toSTL, generate, GENERATORS,
  predicateStats, resetPredicateStats, ALGORITHMS,
} from '../src/index.js';

const HELP = `hull3d: exact 3D convex hulls

Usage:
  hull3d hull <file.xyz|file.obj|-> [options]
  hull3d gen <kind> <n> [--seed S]        print a point cloud as XYZ

Hull options:
  --algo <${ALGORITHMS.join('|')}>   algorithm (default quickhull)
  --seed <n>        shuffle seed for the incremental algorithm (default 1)
  --obj <path>      write the hull as OBJ with polygonal faces
  --stl <path>      write the triangulated hull as ASCII STL
  --json            print the full result as JSON
  --validate        run independent structural checks on the result

Generators: ${Object.keys(GENERATORS).join(', ')}
`;

function parseArgs(argv) {
  const opts = { _: [] };
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a === '--json' || a === '--validate' || a === '--help' || a === '-h') opts[a.replace(/^-+/, '')] = true;
    else if (a.startsWith('--')) opts[a.slice(2)] = argv[++i];
    else opts._.push(a);
  }
  return opts;
}

function readPoints(path) {
  const text = readFileSync(path === '-' ? 0 : path, 'utf8');
  return path.toLowerCase().endsWith('.obj') ? parseOBJVertices(text) : parseXYZ(text);
}

function main(argv) {
  const opts = parseArgs(argv);
  const [cmd, ...rest] = opts._;
  if (!cmd || opts.help || opts.h) {
    process.stdout.write(HELP);
    return 0;
  }
  if (cmd === 'gen') {
    const [kind, n] = rest;
    const pts = generate(kind, Number(n ?? 100), Number(opts.seed ?? 1));
    process.stdout.write(pts.map((p) => p.join(' ')).join('\n') + '\n');
    return 0;
  }
  if (cmd !== 'hull' || rest.length !== 1) {
    process.stderr.write(HELP);
    return 2;
  }
  const points = readPoints(rest[0]);
  resetPredicateStats();
  const t0 = performance.now();
  const hull = convexHull(points, { algorithm: opts.algo ?? 'quickhull', seed: Number(opts.seed ?? 1) });
  const ms = performance.now() - t0;
  if (opts.obj) writeFileSync(opts.obj, toOBJ(points, hull));
  if (opts.stl) writeFileSync(opts.stl, toSTL(points, hull));
  let errors = [];
  if (opts.validate) errors = validateHull(points, hull);
  if (opts.json) {
    process.stdout.write(JSON.stringify({ ...hull, timeMs: ms, predicates: { ...predicateStats }, errors }, null, 2) + '\n');
  } else {
    const lines = [
      `points      ${hull.inputPoints} (${hull.uniquePoints} distinct)`,
      `dimension   ${hull.dimension}`,
      `vertices    ${hull.vertices.length}`,
      `faces       ${hull.faces.length} polygons, ${hull.triangles.length} triangles`,
      `volume      ${hull.volume}`,
      `area        ${hull.area}`,
      `centroid    ${hull.centroid ? hull.centroid.join(' ') : '-'}`,
      `algorithm   ${hull.algorithm} in ${ms.toFixed(2)} ms`,
      `predicates  ${predicateStats.filtered} filtered, ${predicateStats.exact} exact`,
    ];
    if (opts.validate) lines.push(`validation  ${errors.length ? errors.length + ' problems' : 'ok'}`);
    process.stdout.write(lines.join('\n') + '\n');
    for (const e of errors) process.stderr.write(`  ${e}\n`);
  }
  return errors.length ? 1 : 0;
}

try {
  process.exitCode = main(process.argv.slice(2));
} catch (err) {
  process.stderr.write(`hull3d: ${err.message}\n`);
  process.exitCode = 2;
}
