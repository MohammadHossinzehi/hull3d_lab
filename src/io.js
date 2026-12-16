// Small, dependency free readers and writers for point clouds and meshes.

/**
 * Parse whitespace or comma separated XYZ text. Blank lines and lines
 * starting with # are ignored. Extra columns (normals, colours) are dropped.
 */
export function parseXYZ(text) {
  const points = [];
  text.split(/\r?\n/).forEach((line, n) => {
    const t = line.trim();
    if (!t || t.startsWith('#')) return;
    const parts = t.split(/[\s,;]+/).slice(0, 3).map(Number);
    if (parts.length < 3 || parts.some((v) => !Number.isFinite(v))) {
      throw new SyntaxError(`line ${n + 1}: expected three numbers`);
    }
    points.push(parts);
  });
  return points;
}

/** Read the vertex positions of a Wavefront OBJ file. */
export function parseOBJVertices(text) {
  const points = [];
  for (const line of text.split(/\r?\n/)) {
    const t = line.trim();
    if (!t.startsWith('v ')) continue;
    const parts = t.slice(2).trim().split(/\s+/).slice(0, 3).map(Number);
    if (parts.length < 3 || parts.some((v) => !Number.isFinite(v))) throw new SyntaxError(`bad vertex line: ${t}`);
    points.push(parts);
  }
  return points;
}

function compactMesh(points, polygons) {
  const used = [...new Set(polygons.flat())].sort((a, b) => a - b);
  const remap = new Map(used.map((v, k) => [v, k]));
  return { verts: used.map((i) => points[i]), polys: polygons.map((p) => p.map((i) => remap.get(i))) };
}

/** OBJ with only the hull's vertices; faces are the merged polygons. */
export function toOBJ(points, hull, { triangulate = false } = {}) {
  const polys = triangulate ? hull.triangles : hull.faces;
  const { verts, polys: faces } = compactMesh(points, polys);
  const lines = [`# convex hull: ${verts.length} vertices, ${faces.length} faces`];
  for (const v of verts) lines.push(`v ${v.map(fmt).join(' ')}`);
  for (const f of faces) lines.push(`f ${f.map((i) => i + 1).join(' ')}`);
  return lines.join('\n') + '\n';
}

/** ASCII STL of the outward oriented triangulation. */
export function toSTL(points, hull, name = 'hull') {
  const lines = [`solid ${name}`];
  for (const [a, b, c] of hull.triangles) {
    const pa = points[a], pb = points[b], pc = points[c];
    const u = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
    const v = [pc[0] - pa[0], pc[1] - pa[1], pc[2] - pa[2]];
    const n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    const len = Math.hypot(...n) || 1;
    lines.push(`  facet normal ${n.map((x) => fmt(x / len)).join(' ')}`);
    lines.push('    outer loop');
    for (const p of [pa, pb, pc]) lines.push(`      vertex ${p.map(fmt).join(' ')}`);
    lines.push('    endloop');
    lines.push('  endfacet');
  }
  lines.push(`endsolid ${name}`);
  return lines.join('\n') + '\n';
}

// Shortest round tripping representation keeps exact coordinates.
function fmt(x) {
  return String(x);
}
