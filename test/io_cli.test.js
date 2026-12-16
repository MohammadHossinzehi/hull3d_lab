import { test } from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync, spawnSync } from 'node:child_process';
import { mkdtempSync, writeFileSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';
import { convexHull, parseXYZ, parseOBJVertices, toOBJ, toSTL, generate } from '../src/index.js';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const cli = join(root, 'bin', 'hull3d.js');

test('parseXYZ accepts comments, commas and extra columns', () => {
  const pts = parseXYZ('# header\n1 2 3\n\n4,5,6,255,0,0\n  7;8;9  \n');
  assert.deepEqual(pts, [[1, 2, 3], [4, 5, 6], [7, 8, 9]]);
  assert.throws(() => parseXYZ('1 2\n'), SyntaxError);
  assert.throws(() => parseXYZ('1 2 x\n'), SyntaxError);
});

test('OBJ output round trips exactly and keeps only hull vertices', () => {
  const pts = generate('ball', 300, 3);
  const h = convexHull(pts);
  const obj = toOBJ(pts, h);
  const back = parseOBJVertices(obj);
  assert.equal(back.length, h.vertices.length);
  assert.deepEqual(back, h.vertices.map((i) => pts[i]));
  const h2 = convexHull(back);
  assert.equal(h2.faces.length, h.faces.length);
  assert.ok(Math.abs(h2.volume - h.volume) < 1e-12);
  assert.equal((obj.match(/^f /gm) || []).length, h.faces.length);
});

test('STL output has one facet per triangle', () => {
  const pts = generate('sphere', 50, 1);
  const h = convexHull(pts);
  const stl = toSTL(pts, h);
  assert.equal((stl.match(/facet normal/g) || []).length, h.triangles.length);
  assert.ok(stl.startsWith('solid hull'));
});

test('CLI: gen piped into hull with validation', () => {
  const dir = mkdtempSync(join(tmpdir(), 'hull3d-'));
  const xyz = execFileSync('node', [cli, 'gen', 'grid', '64'], { encoding: 'utf8' });
  const file = join(dir, 'grid.xyz');
  writeFileSync(file, xyz);
  const objPath = join(dir, 'out.obj');
  const out = execFileSync('node', [cli, 'hull', file, '--validate', '--obj', objPath], { encoding: 'utf8' });
  assert.match(out, /vertices\s+8/);
  assert.match(out, /faces\s+6 polygons/);
  assert.match(out, /validation\s+ok/);
  assert.equal(parseOBJVertices(readFileSync(objPath, 'utf8')).length, 8);

  const json = JSON.parse(execFileSync('node', [cli, 'hull', file, '--json', '--algo', 'incremental'], { encoding: 'utf8' }));
  assert.equal(json.volume, 27);
  assert.equal(json.algorithm, 'incremental');
});

test('CLI: bad input exits with status 2', () => {
  const r = spawnSync('node', [cli, 'hull', '/definitely/not/here.xyz'], { encoding: 'utf8' });
  assert.equal(r.status, 2);
  assert.match(r.stderr, /hull3d:/);
});
