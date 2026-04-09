/**
 * Lesson 3: Size Field visualization.
 * 3D terrain with size field heatmap, interactive parameter sliders.
 */
const LessonSizeField = {
    ctx: null,
    terrain: null,
    terrainMesh: null,
    sizeFieldMesh: null,
    showingSizeField: false,
    showGradient: false,
    params: { threshold: 2.0, hmin: 5, hmax: 50, growth: 0.3 },

    init() {
        this.ctx = MeshVis.createScene('canvas-sizefield', {
            camX: 20, camY: 25, camZ: 25,
            target: new THREE.Vector3(0, 0, 0),
            grid: false
        });
        if (!this.ctx) return;

        // Generate terrain
        this.terrain = MeshVis.generateTerrain(30, 60);

        this._buildTerrain();
        this._bindControls();
    },

    _computeSizeField() {
        const { data, resolution } = this.terrain;
        const { threshold, hmin, hmax, growth } = this.params;
        const radius = 3; // Simplified window radius

        // Step A: Height deviation (simplified sliding window)
        const sizeField = [];
        for (let j = 0; j < resolution; j++) {
            for (let i = 0; i < resolution; i++) {
                let localMin = Infinity, localMax = -Infinity;
                for (let dj = -radius; dj <= radius; dj++) {
                    for (let di = -radius; di <= radius; di++) {
                        const ni = Math.max(0, Math.min(resolution - 1, i + di));
                        const nj = Math.max(0, Math.min(resolution - 1, j + dj));
                        const z = data[nj * resolution + ni].z;
                        if (z < localMin) localMin = z;
                        if (z > localMax) localMax = z;
                    }
                }
                const hdev = localMax - localMin;

                // Step B: Map to size
                let t = hdev / threshold;
                t = Math.max(0, Math.min(1, t));
                let size = hmax - t * (hmax - hmin);
                sizeField.push(size);
            }
        }

        // Step C: Gradient limiting (simplified)
        if (this.showGradient) {
            const pixelDist = this.terrain.size / (resolution - 1);
            for (let iter = 0; iter < 5; iter++) {
                let changed = false;
                // Forward sweep
                for (let j = 0; j < resolution; j++) {
                    for (let i = 0; i < resolution; i++) {
                        const idx = j * resolution + i;
                        let cur = sizeField[idx];
                        // Check 4 forward neighbors
                        const neighbors = [];
                        if (i > 0) neighbors.push([j * resolution + (i - 1), pixelDist]);
                        if (j > 0) neighbors.push([(j - 1) * resolution + i, pixelDist]);
                        if (i > 0 && j > 0) neighbors.push([(j - 1) * resolution + (i - 1), pixelDist * 1.414]);
                        if (i < resolution - 1 && j > 0) neighbors.push([(j - 1) * resolution + (i + 1), pixelDist * 1.414]);

                        for (const [ni, dist] of neighbors) {
                            const limit = sizeField[ni] + growth * dist;
                            if (limit < cur) { cur = limit; changed = true; }
                        }
                        sizeField[idx] = cur;
                    }
                }
                // Backward sweep
                for (let j = resolution - 1; j >= 0; j--) {
                    for (let i = resolution - 1; i >= 0; i--) {
                        const idx = j * resolution + i;
                        let cur = sizeField[idx];
                        const neighbors = [];
                        if (i < resolution - 1) neighbors.push([j * resolution + (i + 1), pixelDist]);
                        if (j < resolution - 1) neighbors.push([(j + 1) * resolution + i, pixelDist]);
                        if (i < resolution - 1 && j < resolution - 1) neighbors.push([(j + 1) * resolution + (i + 1), pixelDist * 1.414]);
                        if (i > 0 && j < resolution - 1) neighbors.push([(j + 1) * resolution + (i - 1), pixelDist * 1.414]);

                        for (const [ni, dist] of neighbors) {
                            const limit = sizeField[ni] + growth * dist;
                            if (limit < cur) { cur = limit; changed = true; }
                        }
                        sizeField[idx] = cur;
                    }
                }
                if (!changed) break;
            }
        }

        return sizeField;
    },

    _buildTerrain() {
        const scene = this.ctx.scene;
        if (this.terrainMesh) scene.remove(this.terrainMesh);
        if (this.sizeFieldMesh) scene.remove(this.sizeFieldMesh);

        const { data } = this.terrain;
        let zMin = Infinity, zMax = -Infinity;
        for (const d of data) {
            if (d.z < zMin) zMin = d.z;
            if (d.z > zMax) zMax = d.z;
        }

        if (!this.showingSizeField) {
            // Show terrain colored by elevation
            this.terrainMesh = MeshVis.buildTerrainMesh(this.terrain, {
                yScale: 1.5,
                colorFn: (d) => MeshVis.colorRamp((d.z - zMin) / (zMax - zMin))
            });
            scene.add(this.terrainMesh);
        } else {
            // Show size field as colors on the terrain surface
            const sf = this._computeSizeField();
            const { hmin, hmax } = this.params;
            const resolution = this.terrain.resolution;

            this.sizeFieldMesh = MeshVis.buildTerrainMesh(this.terrain, {
                yScale: 1.5,
                colorFn: (d) => {
                    // Find closest grid cell
                    const i = Math.round((d.x / this.terrain.size + 0.5) * (resolution - 1));
                    const j = Math.round((d.y / this.terrain.size + 0.5) * (resolution - 1));
                    const ci = Math.max(0, Math.min(resolution - 1, i));
                    const cj = Math.max(0, Math.min(resolution - 1, j));
                    const size = sf[cj * resolution + ci];
                    // Size field: small (hmin)=red, large (hmax)=blue
                    const t = 1 - (size - hmin) / (hmax - hmin);
                    return MeshVis.colorRamp(Math.max(0, Math.min(1, t)));
                }
            });
            scene.add(this.sizeFieldMesh);
        }
    },

    _bindControls() {
        const rebuild = () => this._buildTerrain();

        document.getElementById('slider-threshold')?.addEventListener('input', (e) => {
            this.params.threshold = parseFloat(e.target.value);
            document.getElementById('val-threshold').textContent = this.params.threshold.toFixed(1);
            if (this.showingSizeField) rebuild();
        });

        document.getElementById('slider-hmin')?.addEventListener('input', (e) => {
            this.params.hmin = parseInt(e.target.value);
            document.getElementById('val-hmin').textContent = this.params.hmin;
            if (this.showingSizeField) rebuild();
        });

        document.getElementById('slider-hmax')?.addEventListener('input', (e) => {
            this.params.hmax = parseInt(e.target.value);
            document.getElementById('val-hmax').textContent = this.params.hmax;
            if (this.showingSizeField) rebuild();
        });

        document.getElementById('slider-growth')?.addEventListener('input', (e) => {
            this.params.growth = parseFloat(e.target.value);
            document.getElementById('val-growth').textContent = this.params.growth.toFixed(2);
            if (this.showingSizeField) rebuild();
        });

        document.getElementById('btn-sf-toggle')?.addEventListener('click', (e) => {
            this.showingSizeField = !this.showingSizeField;
            e.target.classList.toggle('active', this.showingSizeField);
            e.target.textContent = this.showingSizeField ? 'Toggle: Size Field / Terrain' : 'Toggle: Terrain / Size Field';
            rebuild();
        });

        document.getElementById('btn-sf-gradient')?.addEventListener('click', (e) => {
            this.showGradient = !this.showGradient;
            e.target.classList.toggle('active', this.showGradient);
            if (this.showingSizeField) rebuild();
        });
    },

    start() {
        if (this.ctx) this.ctx.startAnimation();
    },

    stop() {
        if (this.ctx) this.ctx.stopAnimation();
    }
};
