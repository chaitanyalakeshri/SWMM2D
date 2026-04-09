/**
 * Lesson 5: Full Pipeline visualization.
 * Shows each step of meshgen_generate() on a 3D terrain.
 */
const LessonPipeline = {
    ctx: null,
    terrain: null,
    cdt: null,
    pipeStep: -1,
    meshGroup: null,
    terrainMesh: null,
    polyGroup: null,
    pointsGroup: null,
    colorBy: 'elevation',

    init() {
        this.ctx = MeshVis.createScene('canvas-pipeline', {
            camX: 25, camY: 30, camZ: 25,
            target: new THREE.Vector3(0, 0, 0),
            grid: false
        });
        if (!this.ctx) return;

        this.terrain = MeshVis.generateTerrain(28, 50);
        this._reset();
        this._bindControls();
    },

    _clearScene() {
        const scene = this.ctx.scene;
        if (this.meshGroup) { scene.remove(this.meshGroup); this.meshGroup = null; }
        if (this.terrainMesh) { scene.remove(this.terrainMesh); this.terrainMesh = null; }
        if (this.polyGroup) { scene.remove(this.polyGroup); this.polyGroup = null; }
        if (this.pointsGroup) { scene.remove(this.pointsGroup); this.pointsGroup = null; }
    },

    _reset() {
        this.pipeStep = -1;
        this._clearScene();
        this._updateStepDisplay();
        this._updateStats(0, 0, 0, '-');

        // Show just terrain
        this._showTerrain();
    },

    _showTerrain() {
        const scene = this.ctx.scene;
        if (this.terrainMesh) scene.remove(this.terrainMesh);

        const { data } = this.terrain;
        let zMin = Infinity, zMax = -Infinity;
        for (const d of data) {
            if (d.z < zMin) zMin = d.z;
            if (d.z > zMax) zMax = d.z;
        }

        this.terrainMesh = MeshVis.buildTerrainMesh(this.terrain, {
            yScale: 1.5,
            colorFn: (d) => MeshVis.colorRamp((d.z - zMin) / (zMax - zMin)),
            opacity: 0.5,
            transparent: true,
        });
        scene.add(this.terrainMesh);
    },

    _runStep() {
        this.pipeStep++;
        if (this.pipeStep > 6) this.pipeStep = 6;
        this._executeStep(this.pipeStep);
        this._updateStepDisplay();
    },

    _runAll() {
        this._clearScene();
        for (let i = 0; i <= 6; i++) {
            this.pipeStep = i;
            this._executeStep(i);
        }
        this._updateStepDisplay();
    },

    _executeStep(step) {
        const scene = this.ctx.scene;

        switch (step) {
            case 0: // Validate - show polygon
                this._clearScene();
                this._showTerrain();
                // Draw domain polygon (octagon)
                this._polyPts = MeshVis.generatePolygon(8, 11);
                this.polyGroup = MeshVis.buildPolygon(this._polyPts, { color: 0xf85149, y: 0.2 });
                scene.add(this.polyGroup);
                this._updateStats(0, 0, 0, 'Validating...');
                break;

            case 1: // Read DEM - highlight terrain
                if (this.terrainMesh) {
                    this.terrainMesh.material.opacity = 1.0;
                    this.terrainMesh.material.transparent = false;
                }
                this._updateStats(0, 0, 0, 'DEM loaded');
                break;

            case 2: { // Compute size field
                if (this.terrainMesh) scene.remove(this.terrainMesh);
                const { data, resolution } = this.terrain;
                let zMin = Infinity, zMax = -Infinity;
                for (const d of data) {
                    if (d.z < zMin) zMin = d.z;
                    if (d.z > zMax) zMax = d.z;
                }

                // Simple size field visualization
                this.terrainMesh = MeshVis.buildTerrainMesh(this.terrain, {
                    yScale: 1.5,
                    colorFn: (d) => {
                        // Approximate height deviation
                        const t = Math.abs(d.z) / (zMax - zMin);
                        return MeshVis.colorRamp(t);
                    }
                });
                scene.add(this.terrainMesh);
                this._updateStats(0, 0, 0, 'Size field computed');
                break;
            }

            case 3: { // Delaunay + CDT
                this.cdt = new CDT2D();
                this.cdt.init(-15, -15, 15, 15);
                this.cdt.setPolygon(this._polyPts);

                // Insert polygon vertices
                const polyIndices = [];
                for (const p of this._polyPts) {
                    polyIndices.push(this.cdt.insertPoint(p.x, p.y));
                }

                // Seed interior (only inside polygon)
                for (let i = 0; i < 30; i++) {
                    const angle = Math.random() * Math.PI * 2;
                    const r = Math.random() * 9;
                    const sx = Math.cos(angle) * r;
                    const sy = Math.sin(angle) * r;
                    if (this.cdt._pointInPolygon(sx, sy)) {
                        this.cdt.insertPoint(sx, sy);
                    }
                }

                // Enforce constraints
                for (let i = 0; i < polyIndices.length; i++) {
                    const next = (i + 1) % polyIndices.length;
                    this.cdt.addConstraint(polyIndices[i], polyIndices[next]);
                }
                this.cdt.removeExterior();

                this._rebuildMesh();
                const s = this._getStats();
                this._updateStats(s.v, s.t, s.e, 'CDT complete');
                break;
            }

            case 4: { // Ruppert refinement
                if (!this.cdt) break;
                const refiner = new RuppertRefiner(this.cdt, () => 6);
                refiner.minAngleThreshold = 21;
                for (let i = 0; i < 200; i++) {
                    if (!refiner.step()) break;
                }
                this._rebuildMesh();
                const s = this._getStats();
                this._updateStats(s.v, s.t, s.e, 'Refined');
                break;
            }

            case 5: { // Interpolate elevations
                if (!this.cdt) break;
                const { data, resolution, size } = this.terrain;
                // Assign z values from terrain
                for (const p of this.cdt.points) {
                    const ti = Math.round((p.x / size + 0.5) * (resolution - 1));
                    const tj = Math.round((p.y / size + 0.5) * (resolution - 1));
                    const ci = Math.max(0, Math.min(resolution - 1, ti));
                    const cj = Math.max(0, Math.min(resolution - 1, tj));
                    const d = data[cj * resolution + ci];
                    p.z = d ? d.z : 0;
                }
                // Remove flat terrain, show mesh on terrain
                if (this.terrainMesh) { scene.remove(this.terrainMesh); this.terrainMesh = null; }
                this._rebuildMesh(true);
                const s = this._getStats();
                this._updateStats(s.v, s.t, s.e, 'Elevations set');
                break;
            }

            case 6: { // Output Mesh2D
                if (!this.cdt) break;
                this._rebuildMesh(true);
                const s = this._getStats();
                this._updateStats(s.v, s.t, s.e, 'Mesh2D ready!');
                break;
            }
        }
    },

    _rebuildMesh(withElevation) {
        const scene = this.ctx.scene;
        if (this.meshGroup) scene.remove(this.meshGroup);
        if (this.pointsGroup) scene.remove(this.pointsGroup);

        const yScale = withElevation ? 1.5 : 0;
        const { data, resolution } = this.terrain;
        let zMin = Infinity, zMax = -Infinity;
        if (withElevation) {
            for (const d of data) {
                if (d.z < zMin) zMin = d.z;
                if (d.z > zMax) zMax = d.z;
            }
        }

        const colorBy = this.colorBy;
        const minAngle = 21;

        this.meshGroup = MeshVis.buildTriangulationMesh(this.cdt, {
            yScale,
            lineColor: 0x58a6ff,
            lineOpacity: 0.5,
            fillOpacity: 0.7,
            colorFn: (tri) => {
                if (colorBy === 'quality') {
                    const ang = this.cdt.minAngle(tri);
                    const t = Math.min(1, ang / 60);
                    return MeshVis.colorRamp(t);
                } else if (colorBy === 'area') {
                    const area = this.cdt.area(tri);
                    const t = Math.min(1, area / 20);
                    return MeshVis.colorRamp(t);
                } else {
                    // elevation
                    if (!withElevation) return { r: 0.1, g: 0.2, b: 0.4 };
                    const p = this.cdt.points;
                    const avgZ = ((p[tri.i].z || 0) + (p[tri.j].z || 0) + (p[tri.k].z || 0)) / 3;
                    return MeshVis.colorRamp((avgZ - zMin) / (zMax - zMin));
                }
            }
        });
        scene.add(this.meshGroup);

        const userPts = this.cdt.points.slice(3);
        this.pointsGroup = MeshVis.buildPoints(userPts, {
            yScale, color: 0x3fb950, size: 0.25
        });
        this.pointsGroup.position.y = 0.05;
        scene.add(this.pointsGroup);
    },

    _getStats() {
        if (!this.cdt) return { v: 0, t: 0, e: 0, minAng: 0 };
        const tris = this.cdt.getTriangles();
        let minAng = Infinity;
        for (const tri of tris) {
            const a = this.cdt.minAngle(tri);
            if (a < minAng) minAng = a;
        }
        // Rough edge count: 3T/2 for closed mesh
        const edgeCount = Math.round(tris.length * 3 / 2);
        return {
            v: this.cdt.points.length - 3,
            t: tris.length,
            e: edgeCount,
            minAng: minAng.toFixed(1)
        };
    },

    _updateStats(v, t, e, step) {
        const el = (id) => document.getElementById(id);
        if (el('pipe-verts')) el('pipe-verts').textContent = v;
        if (el('pipe-tris')) el('pipe-tris').textContent = t;
        if (el('pipe-edges')) el('pipe-edges').textContent = e;
        if (el('pipe-minang')) el('pipe-minang').textContent = this.cdt ? this._getStats().minAng : '-';
        if (el('pipe-current')) el('pipe-current').textContent = step;
    },

    _updateStepDisplay() {
        document.querySelectorAll('.pipe-step').forEach(el => {
            const s = parseInt(el.dataset.step);
            el.classList.remove('active', 'done');
            if (s < this.pipeStep) el.classList.add('done');
            if (s === this.pipeStep) el.classList.add('active');
        });
    },

    _bindControls() {
        document.getElementById('btn-pipe-run')?.addEventListener('click', () => {
            this._runAll();
        });

        document.getElementById('btn-pipe-step')?.addEventListener('click', () => {
            this._runStep();
        });

        document.getElementById('btn-pipe-reset')?.addEventListener('click', () => {
            this._reset();
        });

        document.getElementById('select-color')?.addEventListener('change', (e) => {
            this.colorBy = e.target.value;
            if (this.cdt && this.pipeStep >= 3) {
                this._rebuildMesh(this.pipeStep >= 5);
            }
        });
    },

    start() {
        if (this.ctx) this.ctx.startAnimation();
    },

    stop() {
        if (this.ctx) this.ctx.stopAnimation();
    }
};
