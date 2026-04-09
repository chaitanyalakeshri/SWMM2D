/**
 * Lesson 2: Constrained Delaunay Triangulation.
 * Shows polygon constraint enforcement and exterior removal.
 */
const LessonCDT = {
    ctx: null,
    cdt: null,
    polyPts: null,
    state: 'empty', // 'empty' | 'triangulated' | 'constrained' | 'cleaned'
    meshGroup: null,
    polyGroup: null,
    constraintGroup: null,
    pointsGroup: null,

    init() {
        this.ctx = MeshVis.createScene('canvas-cdt', {
            camX: 0, camY: 35, camZ: 30,
            target: new THREE.Vector3(0, 0, 0),
            gridSize: 40, gridDiv: 20
        });
        if (!this.ctx) return;

        this._bindControls();
        this._generatePolygon();
    },

    _clearScene() {
        const scene = this.ctx.scene;
        if (this.meshGroup) { scene.remove(this.meshGroup); this.meshGroup = null; }
        if (this.polyGroup) { scene.remove(this.polyGroup); this.polyGroup = null; }
        if (this.constraintGroup) { scene.remove(this.constraintGroup); this.constraintGroup = null; }
        if (this.pointsGroup) { scene.remove(this.pointsGroup); this.pointsGroup = null; }
    },

    _generatePolygon() {
        const sides = parseInt(document.getElementById('slider-sides')?.value || '6');
        this._clearScene();

        // Generate polygon
        this.polyPts = MeshVis.generatePolygon(sides, 12);

        // Create CDT and triangulate
        this.cdt = new CDT2D();
        this.cdt.init(-18, -18, 18, 18);
        this.cdt.setPolygon(this.polyPts);

        // Insert polygon vertices
        const polyIndices = [];
        for (const p of this.polyPts) {
            polyIndices.push(this.cdt.insertPoint(p.x, p.y));
        }

        // Insert points both inside and outside the polygon
        // so the exterior triangles are visible before removal
        for (let i = 0; i < 25; i++) {
            const angle = Math.random() * Math.PI * 2;
            const r = Math.random() * 9;
            this.cdt.insertPoint(Math.cos(angle) * r, Math.sin(angle) * r);
        }
        // Scatter some points outside the polygon
        for (let i = 0; i < 12; i++) {
            const angle = Math.random() * Math.PI * 2;
            const r = 13 + Math.random() * 4;
            this.cdt.insertPoint(Math.cos(angle) * r, Math.sin(angle) * r);
        }

        // Store polygon indices for constraint enforcement
        this._polyIndices = polyIndices;

        this.state = 'triangulated';
        this._rebuildDisplay();
    },

    _enforceConstraints() {
        if (this.state !== 'triangulated') return;

        // Add constraints for polygon edges
        const pi = this._polyIndices;
        for (let i = 0; i < pi.length; i++) {
            const next = (i + 1) % pi.length;
            this.cdt.addConstraint(pi[i], pi[next]);
        }

        this.state = 'constrained';
        this._rebuildDisplay();
    },

    _removeExterior() {
        if (this.state !== 'constrained') return;

        this.cdt.removeExterior();
        this.state = 'cleaned';
        this._rebuildDisplay();
    },

    _rebuildDisplay() {
        this._clearScene();
        const scene = this.ctx.scene;

        // Draw polygon outline
        this.polyGroup = MeshVis.buildPolygon(this.polyPts, {
            color: this.state === 'cleaned' ? 0x3fb950 : 0xf85149
        });
        scene.add(this.polyGroup);

        // Build triangulation display
        const dtCopy = new CDT2D();
        dtCopy.points = this.cdt.points;
        dtCopy.triangles = this.cdt.triangles.map(t => ({ ...t }));
        dtCopy._superTri = this.cdt._superTri;
        if (this.state !== 'cleaned') {
            dtCopy.removeSuperTriangle();
        }

        const fillColor = this.state === 'cleaned' ? 0x1a5a3c : 0x1a3a5c;
        this.meshGroup = MeshVis.buildTriangulationMesh(dtCopy, {
            lineColor: this.state === 'cleaned' ? 0x3fb950 : 0x58a6ff,
            lineOpacity: 0.6,
            fillColor,
            fillOpacity: 0.35,
        });
        scene.add(this.meshGroup);

        // Constraint edges
        if (this.state === 'constrained' || this.state === 'cleaned') {
            this.constraintGroup = MeshVis.buildConstraintEdges(
                this.cdt.points, this.cdt.constraints,
                { color: 0xf85149, y: 0.08 }
            );
            scene.add(this.constraintGroup);
        }

        // Points
        const userPts = this.cdt.points.slice(3);
        this.pointsGroup = MeshVis.buildPoints(userPts, { color: 0x3fb950, size: 0.4 });
        this.pointsGroup.position.y = 0.1;
        scene.add(this.pointsGroup);
    },

    _bindControls() {
        document.getElementById('btn-cdt-polygon')?.addEventListener('click', () => {
            this._generatePolygon();
        });

        document.getElementById('btn-cdt-constrain')?.addEventListener('click', () => {
            this._enforceConstraints();
        });

        document.getElementById('btn-cdt-flood')?.addEventListener('click', () => {
            this._removeExterior();
        });

        document.getElementById('btn-cdt-reset')?.addEventListener('click', () => {
            this.state = 'empty';
            this._generatePolygon();
        });

        document.getElementById('slider-sides')?.addEventListener('input', (e) => {
            document.getElementById('val-sides').textContent = e.target.value;
        });
    },

    start() {
        if (this.ctx) this.ctx.startAnimation();
    },

    stop() {
        if (this.ctx) this.ctx.stopAnimation();
    }
};
