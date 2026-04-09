/**
 * Lesson 0: Introduction — rotating demo mesh on terrain.
 */
const LessonIntro = {
    ctx: null,
    meshGroup: null,

    init() {
        this.ctx = MeshVis.createScene('canvas-intro', {
            camX: 15, camY: 20, camZ: 25,
            target: new THREE.Vector3(0, 0, 0),
            gridSize: 30, gridDiv: 15
        });
        if (!this.ctx) return;

        // Generate a small demo terrain
        const terrain = MeshVis.generateTerrain(24, 40);

        // Build terrain mesh
        const terrainMesh = MeshVis.buildTerrainMesh(terrain, {
            yScale: 1,
            colorFn: (d) => MeshVis.colorRamp((d.z + 3) / 10)
        });
        this.ctx.scene.add(terrainMesh);

        // Generate a triangulation on top of the terrain
        const dt = new Delaunay2D();
        dt.init(-12, -12, 12, 12);

        // Seed with semi-random points
        const seed = [
            [-8, -8], [-8, 0], [-8, 8], [0, -8], [0, 0], [0, 8],
            [8, -8], [8, 0], [8, 8], [-4, -4], [-4, 4], [4, -4], [4, 4],
            [-6, -2], [-2, -6], [2, 6], [6, 2], [-3, 1], [1, -3], [3, -1], [-1, 3],
            [-9, -5], [5, -9], [9, 5], [-5, 9], [7, -3], [-7, 3], [-3, -7], [3, 7]
        ];
        for (const [x, y] of seed) {
            dt.insertPoint(x, y);
        }
        dt.removeSuperTriangle();

        // Assign z from terrain
        for (const p of dt.points) {
            const tx = (p.x / 24 + 0.5) * 39;
            const ty = (p.y / 24 + 0.5) * 39;
            const ti = Math.min(39, Math.max(0, Math.round(ty)));
            const tj = Math.min(39, Math.max(0, Math.round(tx)));
            const d = terrain.data[ti * 40 + tj];
            p.z = d ? d.z : 0;
        }

        this.meshGroup = MeshVis.buildTriangulationMesh(dt, {
            yScale: 1,
            lineColor: 0x58a6ff,
            lineOpacity: 0.7,
            fillColor: 0x1a3a5c,
            fillOpacity: 0.35
        });
        this.meshGroup.position.y = 0.1;
        this.ctx.scene.add(this.meshGroup);

        // Add points
        const points = MeshVis.buildPoints(dt.points, { yScale: 1, color: 0x3fb950, size: 0.3 });
        points.position.y = 0.15;
        this.ctx.scene.add(points);
    },

    start() {
        if (this.ctx) this.ctx.startAnimation();
    },

    stop() {
        if (this.ctx) this.ctx.stopAnimation();
    }
};
