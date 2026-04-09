/**
 * Lesson 1: Interactive Delaunay Triangulation.
 * Click to add points, watch Bowyer-Watson in action.
 */
const LessonDelaunay = {
    ctx: null,
    dt: null,
    meshGroup: null,
    pointsGroup: null,
    circleGroup: null,
    showCircles: false,

    init() {
        this.ctx = MeshVis.createScene('canvas-delaunay', {
            camX: 0, camY: 35, camZ: 30,
            target: new THREE.Vector3(0, 0, 0),
            gridSize: 40, gridDiv: 20
        });
        if (!this.ctx) return;

        this._reset();
        this._bindControls();
    },

    _reset() {
        this.dt = new Delaunay2D();
        this.dt.init(-18, -18, 18, 18);
        this._rebuild();
    },

    _rebuild() {
        const scene = this.ctx.scene;

        // Remove old
        if (this.meshGroup) scene.remove(this.meshGroup);
        if (this.pointsGroup) scene.remove(this.pointsGroup);
        if (this.circleGroup) scene.remove(this.circleGroup);

        // Build mesh (skip super-triangle for display)
        const dtCopy = new Delaunay2D();
        dtCopy.points = this.dt.points;
        dtCopy.triangles = this.dt.triangles.map(t => ({ ...t }));
        dtCopy._superTri = this.dt._superTri;
        dtCopy.removeSuperTriangle();

        this.meshGroup = MeshVis.buildTriangulationMesh(dtCopy, {
            lineColor: 0x58a6ff,
            lineOpacity: 0.7,
            fillColor: 0x1a3a5c,
            fillOpacity: 0.4,
        });
        scene.add(this.meshGroup);

        // Points (skip super-triangle vertices)
        const userPts = this.dt.points.slice(3);
        this.pointsGroup = MeshVis.buildPoints(userPts, { color: 0x3fb950, size: 0.5 });
        this.pointsGroup.position.y = 0.1;
        scene.add(this.pointsGroup);

        // Circumcircles
        if (this.showCircles) {
            this.circleGroup = MeshVis.buildCircumcircles(dtCopy, { color: 0xd29922 });
            scene.add(this.circleGroup);
        }
    },

    _addPoint(x, y) {
        // Clamp to reasonable range
        x = Math.max(-17, Math.min(17, x));
        y = Math.max(-17, Math.min(17, y));
        this.dt.insertPoint(x, y);
        this._rebuild();
    },

    _bindControls() {
        const canvas = this.ctx.canvas;

        canvas.addEventListener('click', (e) => {
            // Only handle left-click when not dragging
            const pt = MeshVis.raycastPlane(e, canvas, this.ctx.camera);
            if (pt) this._addPoint(pt.x, pt.z);
        });

        document.getElementById('btn-add-random')?.addEventListener('click', () => {
            const x = (Math.random() - 0.5) * 30;
            const y = (Math.random() - 0.5) * 30;
            this._addPoint(x, y);
        });

        document.getElementById('btn-add-10')?.addEventListener('click', () => {
            for (let i = 0; i < 10; i++) {
                const x = (Math.random() - 0.5) * 30;
                const y = (Math.random() - 0.5) * 30;
                this.dt.insertPoint(x, y);
            }
            this._rebuild();
        });

        document.getElementById('btn-show-circles')?.addEventListener('click', (e) => {
            this.showCircles = !this.showCircles;
            e.target.classList.toggle('active', this.showCircles);
            this._rebuild();
        });

        document.getElementById('btn-clear-delaunay')?.addEventListener('click', () => {
            this._reset();
        });
    },

    start() {
        if (this.ctx) this.ctx.startAnimation();
    },

    stop() {
        if (this.ctx) this.ctx.stopAnimation();
    }
};
