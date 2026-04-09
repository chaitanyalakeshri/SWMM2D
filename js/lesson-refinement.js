/**
 * Lesson 4: Ruppert's Refinement.
 * Step-by-step visualization with play/pause and stats.
 */
const LessonRefinement = {
    ctx: null,
    cdt: null,
    refiner: null,
    meshGroup: null,
    pointsGroup: null,
    badGroup: null,
    playing: false,
    playTimer: null,

    init() {
        this.ctx = MeshVis.createScene('canvas-refinement', {
            camX: 0, camY: 35, camZ: 30,
            target: new THREE.Vector3(0, 0, 0),
            gridSize: 40, gridDiv: 20
        });
        if (!this.ctx) return;

        this._reset();
        this._bindControls();
    },

    _reset() {
        this.playing = false;
        if (this.playTimer) { clearInterval(this.playTimer); this.playTimer = null; }

        // Create an irregular polygon
        this.cdt = new CDT2D();
        this.cdt.init(-20, -20, 20, 20);

        // L-shaped polygon
        const polyPts = [
            { x: -12, y: -12 }, { x: 6, y: -12 }, { x: 6, y: -2 },
            { x: -2, y: -2 }, { x: -2, y: 8 }, { x: -12, y: 8 }
        ];
        this.cdt.setPolygon(polyPts);

        const polyIndices = [];
        for (const p of polyPts) {
            polyIndices.push(this.cdt.insertPoint(p.x, p.y));
        }

        // Add a few interior seed points
        const seeds = [
            [-7, -7], [-3, -7], [2, -7], [-7, -2], [-7, 3],
            [-5, 0], [0, -5], [-8, -10], [3, -8], [-10, 5]
        ];
        for (const [x, y] of seeds) {
            this.cdt.insertPoint(x, y);
        }

        // Enforce polygon constraints
        for (let i = 0; i < polyIndices.length; i++) {
            const next = (i + 1) % polyIndices.length;
            this.cdt.addConstraint(polyIndices[i], polyIndices[next]);
        }
        this.cdt.removeExterior();

        // Size field: larger towards center, smaller at edges
        const sizeFieldFn = (cx, cy) => {
            return 8; // Uniform size for clarity
        };

        const minAngle = parseInt(document.getElementById('slider-minangle')?.value || '21');
        this.refiner = new RuppertRefiner(this.cdt, sizeFieldFn);
        this.refiner.minAngleThreshold = minAngle;
        this.refiner.buildQueue();

        this._rebuildDisplay();
        this._updateStats();
    },

    _rebuildDisplay() {
        const scene = this.ctx.scene;
        if (this.meshGroup) scene.remove(this.meshGroup);
        if (this.pointsGroup) scene.remove(this.pointsGroup);
        if (this.badGroup) scene.remove(this.badGroup);

        const tris = this.cdt.getTriangles();
        const minAngle = this.refiner.minAngleThreshold;

        // Color triangles by quality
        this.meshGroup = MeshVis.buildTriangulationMesh(this.cdt, {
            lineColor: 0x58a6ff,
            lineOpacity: 0.6,
            fillOpacity: 0.5,
            colorFn: (tri) => {
                const ang = this.cdt.minAngle(tri);
                if (ang < minAngle) {
                    // Bad: red/orange
                    const t = ang / minAngle;
                    return { r: 1.0, g: t * 0.5, b: 0.1 };
                }
                // Good: green/blue gradient
                const t = Math.min(1, (ang - minAngle) / (60 - minAngle));
                return { r: 0.1, g: 0.3 + t * 0.5, b: 0.5 + t * 0.3 };
            }
        });
        scene.add(this.meshGroup);

        // Points
        const userPts = this.cdt.points.slice(3);
        this.pointsGroup = MeshVis.buildPoints(userPts, { color: 0x3fb950, size: 0.35 });
        this.pointsGroup.position.y = 0.1;
        scene.add(this.pointsGroup);

        // Highlight worst triangle
        const badTris = tris.filter(t => this.cdt.minAngle(t) < minAngle);
        if (badTris.length > 0) {
            // Find the worst
            let worst = badTris[0], worstAngle = this.cdt.minAngle(badTris[0]);
            for (const t of badTris) {
                const a = this.cdt.minAngle(t);
                if (a < worstAngle) { worst = t; worstAngle = a; }
            }

            // Draw circumcircle of worst triangle
            const cc = this.cdt.circumcircle(worst);
            if (cc && cc.r < 50) {
                const circleGeom = new THREE.BufferGeometry();
                const verts = [];
                for (let i = 0; i <= 48; i++) {
                    const angle = (i / 48) * Math.PI * 2;
                    verts.push(cc.cx + Math.cos(angle) * cc.r, 0.15, cc.cy + Math.sin(angle) * cc.r);
                }
                circleGeom.setAttribute('position', new THREE.Float32BufferAttribute(verts, 3));
                this.badGroup = new THREE.Line(circleGeom, new THREE.LineBasicMaterial({
                    color: 0xf85149, transparent: true, opacity: 0.6
                }));
                scene.add(this.badGroup);
            }
        }

        // Draw constraint edges
        const constraintEdges = MeshVis.buildConstraintEdges(
            this.cdt.points, this.cdt.constraints,
            { color: 0xf85149, y: 0.06 }
        );
        scene.add(constraintEdges);
    },

    _step() {
        const inserted = this.refiner.step();
        if (!inserted) {
            this.playing = false;
            if (this.playTimer) { clearInterval(this.playTimer); this.playTimer = null; }
            const btn = document.getElementById('btn-ref-play');
            if (btn) btn.textContent = 'Play';
        }
        this._rebuildDisplay();
        this._updateStats();
        return inserted;
    },

    _updateStats() {
        const stats = this.refiner.stats();
        const el = (id) => document.getElementById(id);
        if (el('stat-tris')) el('stat-tris').textContent = stats.triangles;
        if (el('stat-pts')) el('stat-pts').textContent = stats.points;
        if (el('stat-minang')) el('stat-minang').textContent = stats.minAngle;
        if (el('stat-steps')) el('stat-steps').textContent = stats.steps;
    },

    _bindControls() {
        document.getElementById('btn-ref-step')?.addEventListener('click', () => {
            this._step();
        });

        document.getElementById('btn-ref-play')?.addEventListener('click', (e) => {
            this.playing = !this.playing;
            e.target.textContent = this.playing ? 'Pause' : 'Play';
            if (this.playing) {
                this.playTimer = setInterval(() => this._step(), 200);
            } else {
                if (this.playTimer) { clearInterval(this.playTimer); this.playTimer = null; }
            }
        });

        document.getElementById('btn-ref-fast')?.addEventListener('click', () => {
            for (let i = 0; i < 50; i++) {
                if (!this._step()) break;
            }
        });

        document.getElementById('btn-ref-reset')?.addEventListener('click', () => {
            this._reset();
        });

        document.getElementById('slider-minangle')?.addEventListener('input', (e) => {
            document.getElementById('val-minangle').textContent = e.target.value;
        });
    },

    start() {
        if (this.ctx) this.ctx.startAnimation();
    },

    stop() {
        if (this.ctx) this.ctx.stopAnimation();
        this.playing = false;
        if (this.playTimer) { clearInterval(this.playTimer); this.playTimer = null; }
    }
};
