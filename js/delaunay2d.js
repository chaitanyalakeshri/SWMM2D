/**
 * Incremental Delaunay triangulation in 2D (Bowyer-Watson).
 * Used by all interactive lessons. Mirrors the algorithm in SWMM2D's delaunay_core.c.
 */
class Delaunay2D {
    constructor() {
        this.points = [];      // [{x, y}]
        this.triangles = [];   // [{i, j, k, alive}]
        this.halfedges = [];   // adjacency (not fully maintained here for simplicity)
        this._superTri = null;
    }

    /** Initialize with a bounding super-triangle. */
    init(minX, minY, maxX, maxY) {
        this.points = [];
        this.triangles = [];

        const dx = maxX - minX;
        const dy = maxY - minY;
        const dmax = Math.max(dx, dy);
        const cx = (minX + maxX) / 2;
        const cy = (minY + maxY) / 2;

        // Large super-triangle enclosing the domain
        const p0 = { x: cx - 20 * dmax, y: cy - dmax };
        const p1 = { x: cx, y: cy + 20 * dmax };
        const p2 = { x: cx + 20 * dmax, y: cy - dmax };

        this.points.push(p0, p1, p2);
        this.triangles.push({ i: 0, j: 1, k: 2, alive: true });
        this._superTri = [0, 1, 2];
    }

    /** Insert a point and re-triangulate using Bowyer-Watson. */
    insertPoint(x, y) {
        const pi = this.points.length;
        this.points.push({ x, y });

        // Find all triangles whose circumcircle contains the new point
        const badTris = [];
        for (let t = 0; t < this.triangles.length; t++) {
            const tri = this.triangles[t];
            if (!tri.alive) continue;
            if (this._inCircumcircle(tri, x, y)) {
                badTris.push(t);
            }
        }

        // Find the boundary polygon of the cavity
        const edges = [];
        for (const t of badTris) {
            const tri = this.triangles[t];
            const triEdges = [[tri.i, tri.j], [tri.j, tri.k], [tri.k, tri.i]];
            for (const [a, b] of triEdges) {
                // Edge is on boundary if it's not shared with another bad triangle
                let shared = false;
                for (const t2 of badTris) {
                    if (t2 === t) continue;
                    const tri2 = this.triangles[t2];
                    if (this._hasEdge(tri2, a, b)) { shared = true; break; }
                }
                if (!shared) edges.push([a, b]);
            }
        }

        // Remove bad triangles
        for (const t of badTris) {
            this.triangles[t].alive = false;
        }

        // Create new triangles from cavity boundary to new point
        for (const [a, b] of edges) {
            this.triangles.push({ i: a, j: b, k: pi, alive: true });
        }

        return pi;
    }

    /** Remove super-triangle vertices and any triangles referencing them. */
    removeSuperTriangle() {
        if (!this._superTri) return;
        const [s0, s1, s2] = this._superTri;
        for (const tri of this.triangles) {
            if (!tri.alive) continue;
            if (tri.i === s0 || tri.i === s1 || tri.i === s2 ||
                tri.j === s0 || tri.j === s1 || tri.j === s2 ||
                tri.k === s0 || tri.k === s1 || tri.k === s2) {
                tri.alive = false;
            }
        }
    }

    /** Get alive triangles as array of {i,j,k}. */
    getTriangles() {
        return this.triangles.filter(t => t.alive);
    }

    /** Get circumcircle of a triangle. */
    circumcircle(tri) {
        const p = this.points;
        const ax = p[tri.i].x, ay = p[tri.i].y;
        const bx = p[tri.j].x, by = p[tri.j].y;
        const cx = p[tri.k].x, cy = p[tri.k].y;

        const D = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
        if (Math.abs(D) < 1e-12) return null;

        const ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / D;
        const uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / D;
        const r = Math.sqrt((ax - ux) * (ax - ux) + (ay - uy) * (ay - uy));

        return { cx: ux, cy: uy, r };
    }

    /** Check if point (px,py) is inside the circumcircle of tri. */
    _inCircumcircle(tri, px, py) {
        const cc = this.circumcircle(tri);
        if (!cc) return false;
        const dx = px - cc.cx;
        const dy = py - cc.cy;
        return (dx * dx + dy * dy) < (cc.r * cc.r);
    }

    /** Check if a triangle has edge (a,b) in any orientation. */
    _hasEdge(tri, a, b) {
        return (tri.i === b && tri.j === a) ||
               (tri.j === b && tri.k === a) ||
               (tri.k === b && tri.i === a);
    }

    /** Compute minimum angle of a triangle in degrees. */
    minAngle(tri) {
        const p = this.points;
        const ax = p[tri.i].x, ay = p[tri.i].y;
        const bx = p[tri.j].x, by = p[tri.j].y;
        const cx = p[tri.k].x, cy = p[tri.k].y;

        const a2 = (bx - cx) ** 2 + (by - cy) ** 2;
        const b2 = (ax - cx) ** 2 + (ay - cy) ** 2;
        const c2 = (ax - bx) ** 2 + (ay - by) ** 2;

        const a = Math.sqrt(a2), b = Math.sqrt(b2), c = Math.sqrt(c2);
        if (a < 1e-12 || b < 1e-12 || c < 1e-12) return 0;

        const angA = Math.acos(Math.max(-1, Math.min(1, (b2 + c2 - a2) / (2 * b * c))));
        const angB = Math.acos(Math.max(-1, Math.min(1, (a2 + c2 - b2) / (2 * a * c))));
        const angC = Math.PI - angA - angB;

        return Math.min(angA, angB, angC) * 180 / Math.PI;
    }

    /** Area of a triangle. */
    area(tri) {
        const p = this.points;
        const ax = p[tri.i].x, ay = p[tri.i].y;
        const bx = p[tri.j].x, by = p[tri.j].y;
        const cx = p[tri.k].x, cy = p[tri.k].y;
        return Math.abs((bx - ax) * (cy - ay) - (cx - ax) * (by - ay)) / 2;
    }

    /** Radius-edge ratio (circumradius / shortest edge). */
    radiusEdgeRatio(tri) {
        const cc = this.circumcircle(tri);
        if (!cc) return Infinity;
        const p = this.points;
        const e1 = Math.sqrt((p[tri.i].x - p[tri.j].x) ** 2 + (p[tri.i].y - p[tri.j].y) ** 2);
        const e2 = Math.sqrt((p[tri.j].x - p[tri.k].x) ** 2 + (p[tri.j].y - p[tri.k].y) ** 2);
        const e3 = Math.sqrt((p[tri.k].x - p[tri.i].x) ** 2 + (p[tri.k].y - p[tri.i].y) ** 2);
        return cc.r / Math.min(e1, e2, e3);
    }
}

/**
 * CDT constraint enforcement via edge-flipping + point-in-polygon exterior removal.
 */
class CDT2D extends Delaunay2D {
    constructor() {
        super();
        this.constraints = [];       // [{a, b}] point index pairs
        this.constrainedEdges = new Set();  // "min-max" string keys
        this._polygon = null;        // polygon points for point-in-polygon test
    }

    _edgeKey(a, b) {
        return Math.min(a, b) + '-' + Math.max(a, b);
    }

    /** Check if edge (a,b) exists in any alive triangle. */
    _edgeExists(a, b) {
        for (const tri of this.triangles) {
            if (!tri.alive) continue;
            const verts = [tri.i, tri.j, tri.k];
            const ai = verts.indexOf(a);
            if (ai === -1) continue;
            const bi = verts.indexOf(b);
            if (bi === -1) continue;
            return true;
        }
        return false;
    }

    /** Find the two triangles sharing edge (a,b). Returns [t1_idx, t2_idx] or null. */
    _findTriPair(a, b) {
        const result = [];
        for (let t = 0; t < this.triangles.length; t++) {
            const tri = this.triangles[t];
            if (!tri.alive) continue;
            const verts = [tri.i, tri.j, tri.k];
            if (verts.includes(a) && verts.includes(b)) {
                result.push(t);
            }
        }
        return result.length === 2 ? result : null;
    }

    /** Get the vertex of a triangle that is not a or b. */
    _oppositeVertex(tri, a, b) {
        if (tri.i !== a && tri.i !== b) return tri.i;
        if (tri.j !== a && tri.j !== b) return tri.j;
        return tri.k;
    }

    /** Check if two segments (a-b) and (c-d) properly intersect. */
    _segmentsIntersect(ax, ay, bx, by, cx, cy, dx, dy) {
        const d1 = (dx - cx) * (ay - cy) - (dy - cy) * (ax - cx);
        const d2 = (dx - cx) * (by - cy) - (dy - cy) * (bx - cx);
        const d3 = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
        const d4 = (bx - ax) * (dy - ay) - (by - ay) * (dx - ax);

        if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
            ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))) {
            return true;
        }
        return false;
    }

    /** Flip edge (a,b) shared by two triangles into the other diagonal.
     *  Returns true if flipped successfully. */
    _flipEdge(a, b) {
        const pair = this._findTriPair(a, b);
        if (!pair) return false;

        const [t1i, t2i] = pair;
        const tri1 = this.triangles[t1i];
        const tri2 = this.triangles[t2i];

        const c = this._oppositeVertex(tri1, a, b);
        const d = this._oppositeVertex(tri2, a, b);

        // Check if the quad (a, c, b, d) is convex — flipping a concave quad
        // would create overlapping triangles.
        if (!this._isConvexQuad(a, c, b, d)) return false;

        // Kill old triangles, create two new ones with diagonal c-d
        tri1.alive = false;
        tri2.alive = false;
        this.triangles.push({ i: c, j: d, k: a, alive: true });
        this.triangles.push({ i: d, j: c, k: b, alive: true });
        return true;
    }

    /** Check if quad (p1, p2, p3, p4) is convex (all cross products same sign). */
    _isConvexQuad(pi1, pi2, pi3, pi4) {
        const p = this.points;
        const pts = [p[pi1], p[pi2], p[pi3], p[pi4]];
        let pos = 0, neg = 0;
        for (let i = 0; i < 4; i++) {
            const a = pts[i];
            const b = pts[(i + 1) % 4];
            const c = pts[(i + 2) % 4];
            const cross = (b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x);
            if (cross > 0) pos++;
            else if (cross < 0) neg++;
        }
        return pos === 0 || neg === 0;
    }

    /**
     * Enforce a constraint edge (a,b) by flipping crossing edges.
     * Simplified approach: find edges that cross the constraint and flip them
     * iteratively until the constraint edge exists in the mesh.
     */
    enforceConstraint(a, b) {
        const p = this.points;
        const maxIter = 200;

        for (let iter = 0; iter < maxIter; iter++) {
            // Check if edge already exists
            if (this._edgeExists(a, b)) return true;

            // Find an edge that crosses the constraint segment
            let flipped = false;
            for (let t = 0; t < this.triangles.length; t++) {
                const tri = this.triangles[t];
                if (!tri.alive) continue;

                const edges = [[tri.i, tri.j], [tri.j, tri.k], [tri.k, tri.i]];
                for (const [e1, e2] of edges) {
                    // Skip edges that share a vertex with the constraint
                    if (e1 === a || e1 === b || e2 === a || e2 === b) continue;
                    // Skip already-constrained edges
                    if (this.constrainedEdges.has(this._edgeKey(e1, e2))) continue;

                    // Check if this edge crosses the constraint
                    if (this._segmentsIntersect(
                        p[a].x, p[a].y, p[b].x, p[b].y,
                        p[e1].x, p[e1].y, p[e2].x, p[e2].y
                    )) {
                        if (this._flipEdge(e1, e2)) {
                            flipped = true;
                            break;
                        }
                    }
                }
                if (flipped) break;
            }

            if (!flipped) break; // No more edges to flip
        }

        return this._edgeExists(a, b);
    }

    /** Add and enforce a constraint edge. */
    addConstraint(a, b) {
        this.constraints.push({ a, b });
        this.constrainedEdges.add(this._edgeKey(a, b));
        this.enforceConstraint(a, b);
    }

    /** Set the polygon for point-in-polygon exterior removal. */
    setPolygon(polygonPoints) {
        this._polygon = polygonPoints;
    }

    /** Point-in-polygon test (ray casting algorithm). */
    _pointInPolygon(px, py) {
        if (!this._polygon) return true;
        const poly = this._polygon;
        let inside = false;
        for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
            const xi = poly[i].x, yi = poly[i].y;
            const xj = poly[j].x, yj = poly[j].y;
            if (((yi > py) !== (yj > py)) &&
                (px < (xj - xi) * (py - yi) / (yj - yi) + xi)) {
                inside = !inside;
            }
        }
        return inside;
    }

    /** Remove exterior triangles using flood-fill (stops at constrained edges),
     *  with point-in-polygon fallback for robustness. */
    removeExterior() {
        const tris = this.triangles;
        const p = this.points;

        // Primary method: flood-fill from super-triangle
        const exterior = new Set();
        const edgeToTri = new Map();
        for (let t = 0; t < tris.length; t++) {
            if (!tris[t].alive) continue;
            const tri = tris[t];
            const edges = [[tri.i, tri.j], [tri.j, tri.k], [tri.k, tri.i]];
            for (const [a, b] of edges) {
                const key = this._edgeKey(a, b);
                if (!edgeToTri.has(key)) edgeToTri.set(key, []);
                edgeToTri.get(key).push(t);
            }
        }

        // Seed: triangles touching super-triangle vertices
        const [s0, s1, s2] = this._superTri;
        const queue = [];
        for (let t = 0; t < tris.length; t++) {
            if (!tris[t].alive) continue;
            const tri = tris[t];
            if (tri.i === s0 || tri.i === s1 || tri.i === s2 ||
                tri.j === s0 || tri.j === s1 || tri.j === s2 ||
                tri.k === s0 || tri.k === s1 || tri.k === s2) {
                exterior.add(t);
                queue.push(t);
            }
        }

        // BFS flood-fill, stopping at constrained edges
        while (queue.length > 0) {
            const t = queue.shift();
            const tri = tris[t];
            const edges = [[tri.i, tri.j], [tri.j, tri.k], [tri.k, tri.i]];
            for (const [a, b] of edges) {
                const key = this._edgeKey(a, b);
                if (this.constrainedEdges.has(key)) continue;
                const neighbors = edgeToTri.get(key) || [];
                for (const n of neighbors) {
                    if (n !== t && !exterior.has(n)) {
                        exterior.add(n);
                        queue.push(n);
                    }
                }
            }
        }

        // Apply flood-fill results
        for (const t of exterior) {
            tris[t].alive = false;
        }

        // Fallback: any surviving triangle whose centroid is outside the polygon
        // also gets removed (catches cases where flood-fill leaked or missed)
        if (this._polygon) {
            for (let t = 0; t < tris.length; t++) {
                const tri = tris[t];
                if (!tri.alive) continue;
                // Also remove any triangle still touching super-triangle vertices
                if (tri.i === s0 || tri.i === s1 || tri.i === s2 ||
                    tri.j === s0 || tri.j === s1 || tri.j === s2 ||
                    tri.k === s0 || tri.k === s1 || tri.k === s2) {
                    tri.alive = false;
                    continue;
                }
                const cx = (p[tri.i].x + p[tri.j].x + p[tri.k].x) / 3;
                const cy = (p[tri.i].y + p[tri.j].y + p[tri.k].y) / 3;
                if (!this._pointInPolygon(cx, cy)) {
                    tri.alive = false;
                }
            }
        }
    }
}

/**
 * Simple Ruppert-like refinement for interactive demos.
 */
class RuppertRefiner {
    constructor(cdt, sizeFieldFn) {
        this.cdt = cdt;
        this.sizeFieldFn = sizeFieldFn || (() => Infinity);
        this.minAngleThreshold = 21; // degrees
        this.queue = [];
        this.steps = 0;
    }

    /** Build the priority queue of bad triangles. */
    buildQueue() {
        this.queue = [];
        const tris = this.cdt.getTriangles();
        for (const tri of tris) {
            if (this._isBad(tri)) {
                this.queue.push({ tri, score: this.cdt.radiusEdgeRatio(tri) });
            }
        }
        this.queue.sort((a, b) => b.score - a.score);
    }

    /** Check if a triangle is bad (angle or area). */
    _isBad(tri) {
        if (!tri.alive) return false;
        const minAng = this.cdt.minAngle(tri);
        if (minAng < this.minAngleThreshold) return true;

        const area = this.cdt.area(tri);
        const p = this.cdt.points;
        const cx = (p[tri.i].x + p[tri.j].x + p[tri.k].x) / 3;
        const cy = (p[tri.i].y + p[tri.j].y + p[tri.k].y) / 3;
        const maxArea = this.sizeFieldFn(cx, cy);
        if (area > maxArea) return true;

        return false;
    }

    /** Perform one refinement step. Returns true if a point was inserted. */
    step() {
        // Rebuild queue with only alive bad tris
        this.queue = this.queue.filter(e => e.tri.alive && this._isBad(e.tri));
        if (this.queue.length === 0) {
            this.buildQueue();
            if (this.queue.length === 0) return false;
        }

        this.queue.sort((a, b) => b.score - a.score);
        const worst = this.queue.shift();
        if (!worst || !worst.tri.alive) return false;

        // Compute circumcenter
        const cc = this.cdt.circumcircle(worst.tri);
        if (!cc) return false;

        // Insert circumcenter
        this.cdt.insertPoint(cc.cx, cc.cy);
        this.steps++;
        return true;
    }

    /** Get stats. */
    stats() {
        const tris = this.cdt.getTriangles();
        let minAng = Infinity;
        for (const tri of tris) {
            const a = this.cdt.minAngle(tri);
            if (a < minAng) minAng = a;
        }
        return {
            triangles: tris.length,
            points: this.cdt.points.length - 3, // minus super-triangle
            minAngle: minAng.toFixed(1),
            steps: this.steps
        };
    }
}
