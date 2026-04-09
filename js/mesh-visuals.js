/**
 * Shared Three.js visualization helpers for all lessons.
 */
const MeshVis = {
    /** Create a standard scene + camera + renderer for a canvas. */
    createScene(canvasId, opts = {}) {
        const canvas = document.getElementById(canvasId);
        if (!canvas) return null;

        const renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: false });
        renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
        renderer.setClearColor(0x0a0e14, 1);

        const scene = new THREE.Scene();

        const fov = opts.fov || 50;
        const camera = new THREE.PerspectiveCamera(fov, 1, 0.1, 1000);
        camera.position.set(
            opts.camX || 0,
            opts.camY || 30,
            opts.camZ || 40
        );

        const controls = new SimpleOrbitControls(camera, canvas);
        if (opts.target) controls.target.copy(opts.target);

        // Lights
        const ambient = new THREE.AmbientLight(0x404060, 0.6);
        scene.add(ambient);
        const dir = new THREE.DirectionalLight(0xffffff, 0.8);
        dir.position.set(10, 30, 20);
        scene.add(dir);

        // Grid helper
        if (opts.grid !== false) {
            const grid = new THREE.GridHelper(opts.gridSize || 40, opts.gridDiv || 20, 0x30363d, 0x1a1f26);
            scene.add(grid);
        }

        const ctx = { canvas, renderer, scene, camera, controls, animating: false };

        // Resize handler
        const resize = () => {
            const parent = canvas.parentElement;
            if (!parent) return;
            const w = parent.clientWidth;
            const h = parent.clientHeight;
            renderer.setSize(w, h, false);
            camera.aspect = w / h;
            camera.updateProjectionMatrix();
        };
        window.addEventListener('resize', resize);
        // Initial resize in next frame
        requestAnimationFrame(resize);

        // Animate loop
        const animate = () => {
            if (!ctx.animating) return;
            requestAnimationFrame(animate);
            controls.update();
            renderer.render(scene, camera);
        };
        ctx.startAnimation = () => {
            if (ctx.animating) return;
            ctx.animating = true;
            resize();
            animate();
        };
        ctx.stopAnimation = () => { ctx.animating = false; };

        return ctx;
    },

    /** Build a wireframe triangulation mesh from Delaunay2D data.
     *  Points are in 2D; y is used as the "up" axis in Three.js (so 2D x->3D x, 2D y->3D z). */
    buildTriangulationMesh(dt, opts = {}) {
        const group = new THREE.Group();
        const pts = dt.points;
        const tris = dt.getTriangles();
        const yScale = opts.yScale || 0;
        const showFill = opts.fill !== false;
        const colorFn = opts.colorFn || null;

        // Filled triangles
        if (showFill) {
            const geom = new THREE.BufferGeometry();
            const verts = [];
            const colors = [];
            const useColor = !!colorFn;

            for (const tri of tris) {
                const a = pts[tri.i], b = pts[tri.j], c = pts[tri.k];
                verts.push(a.x, (a.z || 0) * yScale, a.y);
                verts.push(b.x, (b.z || 0) * yScale, b.y);
                verts.push(c.x, (c.z || 0) * yScale, c.y);

                if (useColor) {
                    const col = colorFn(tri);
                    colors.push(col.r, col.g, col.b);
                    colors.push(col.r, col.g, col.b);
                    colors.push(col.r, col.g, col.b);
                }
            }

            geom.setAttribute('position', new THREE.Float32BufferAttribute(verts, 3));
            if (useColor) {
                geom.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
            }
            geom.computeVertexNormals();

            const mat = new THREE.MeshPhongMaterial({
                color: useColor ? 0xffffff : (opts.fillColor || 0x1a3a5c),
                vertexColors: useColor,
                side: THREE.DoubleSide,
                transparent: true,
                opacity: opts.fillOpacity || 0.6,
                flatShading: true,
            });

            group.add(new THREE.Mesh(geom, mat));
        }

        // Wireframe edges
        const lineGeom = new THREE.BufferGeometry();
        const lineVerts = [];
        for (const tri of tris) {
            const a = pts[tri.i], b = pts[tri.j], c = pts[tri.k];
            const ay = (a.z || 0) * yScale, by = (b.z || 0) * yScale, cy = (c.z || 0) * yScale;
            lineVerts.push(a.x, ay, a.y, b.x, by, b.y);
            lineVerts.push(b.x, by, b.y, c.x, cy, c.y);
            lineVerts.push(c.x, cy, c.y, a.x, ay, a.y);
        }
        lineGeom.setAttribute('position', new THREE.Float32BufferAttribute(lineVerts, 3));
        const lineMat = new THREE.LineBasicMaterial({
            color: opts.lineColor || 0x58a6ff,
            transparent: true,
            opacity: opts.lineOpacity || 0.5,
        });
        group.add(new THREE.LineSegments(lineGeom, lineMat));

        return group;
    },

    /** Build point sprites. */
    buildPoints(points, opts = {}) {
        const geom = new THREE.BufferGeometry();
        const verts = [];
        const yScale = opts.yScale || 0;
        for (const p of points) {
            verts.push(p.x, (p.z || 0) * yScale, p.y);
        }
        geom.setAttribute('position', new THREE.Float32BufferAttribute(verts, 3));

        const mat = new THREE.PointsMaterial({
            color: opts.color || 0x3fb950,
            size: opts.size || 0.4,
            sizeAttenuation: true,
        });

        return new THREE.Points(geom, mat);
    },

    /** Build circumcircle rings for visible triangles. */
    buildCircumcircles(dt, opts = {}) {
        const group = new THREE.Group();
        const tris = dt.getTriangles();
        const yScale = opts.yScale || 0;
        const segments = 48;

        for (const tri of tris) {
            const cc = dt.circumcircle(tri);
            if (!cc || cc.r > 100) continue;

            const circleGeom = new THREE.BufferGeometry();
            const circVerts = [];
            for (let i = 0; i <= segments; i++) {
                const angle = (i / segments) * Math.PI * 2;
                circVerts.push(
                    cc.cx + Math.cos(angle) * cc.r,
                    0.01,
                    cc.cy + Math.sin(angle) * cc.r
                );
            }
            circleGeom.setAttribute('position', new THREE.Float32BufferAttribute(circVerts, 3));
            const circMat = new THREE.LineBasicMaterial({
                color: opts.color || 0xd29922,
                transparent: true,
                opacity: 0.25,
            });
            group.add(new THREE.Line(circleGeom, circMat));
        }
        return group;
    },

    /** Build a highlighted polygon outline. */
    buildPolygon(points, opts = {}) {
        const geom = new THREE.BufferGeometry();
        const verts = [];
        const y = opts.y || 0.05;
        for (let i = 0; i < points.length; i++) {
            const p = points[i];
            verts.push(p.x, y, p.y);
        }
        // Close the loop
        verts.push(points[0].x, y, points[0].y);
        geom.setAttribute('position', new THREE.Float32BufferAttribute(verts, 3));

        const mat = new THREE.LineBasicMaterial({
            color: opts.color || 0xf85149,
            linewidth: 2,
        });
        return new THREE.Line(geom, mat);
    },

    /** Build constrained edges as thick lines. */
    buildConstraintEdges(points, constraints, opts = {}) {
        const geom = new THREE.BufferGeometry();
        const verts = [];
        const y = opts.y || 0.05;
        for (const c of constraints) {
            const a = points[c.a], b = points[c.b];
            verts.push(a.x, y, a.y);
            verts.push(b.x, y, b.y);
        }
        geom.setAttribute('position', new THREE.Float32BufferAttribute(verts, 3));
        const mat = new THREE.LineBasicMaterial({
            color: opts.color || 0xf85149,
            linewidth: 2,
        });
        return new THREE.LineSegments(geom, mat);
    },

    /** Generate a regular polygon. */
    generatePolygon(sides, radius) {
        const pts = [];
        for (let i = 0; i < sides; i++) {
            const angle = (i / sides) * Math.PI * 2 - Math.PI / 2;
            pts.push({
                x: Math.cos(angle) * radius,
                y: Math.sin(angle) * radius
            });
        }
        return pts;
    },

    /** Generate a procedural terrain heightmap. */
    generateTerrain(size, resolution) {
        const data = [];
        for (let j = 0; j < resolution; j++) {
            for (let i = 0; i < resolution; i++) {
                const x = (i / (resolution - 1) - 0.5) * size;
                const y = (j / (resolution - 1) - 0.5) * size;
                // Mix of frequencies for interesting terrain
                let h = 0;
                h += 3.0 * Math.sin(x * 0.3) * Math.cos(y * 0.2);
                h += 1.5 * Math.sin(x * 0.7 + 1) * Math.sin(y * 0.5 + 2);
                h += 0.8 * Math.cos(x * 1.3 + y * 0.9);
                // Ridge
                h += 4.0 * Math.exp(-((x - 3) * (x - 3) + y * y) * 0.02);
                // Valley
                h -= 2.0 * Math.exp(-(x * x + (y + 5) * (y + 5)) * 0.05);
                data.push({ x, y, z: h });
            }
        }
        return { data, resolution, size };
    },

    /** Build a terrain surface mesh from heightmap data. */
    buildTerrainMesh(terrain, opts = {}) {
        const { data, resolution } = terrain;
        const yScale = opts.yScale || 1;
        const geom = new THREE.BufferGeometry();
        const verts = [];
        const colors = [];
        const indices = [];
        const colorFn = opts.colorFn || null;

        for (let j = 0; j < resolution; j++) {
            for (let i = 0; i < resolution; i++) {
                const d = data[j * resolution + i];
                verts.push(d.x, d.z * yScale, d.y);
                if (colorFn) {
                    const c = colorFn(d);
                    colors.push(c.r, c.g, c.b);
                }
            }
        }

        for (let j = 0; j < resolution - 1; j++) {
            for (let i = 0; i < resolution - 1; i++) {
                const a = j * resolution + i;
                const b = a + 1;
                const c = a + resolution;
                const d = c + 1;
                indices.push(a, c, b);
                indices.push(b, c, d);
            }
        }

        geom.setAttribute('position', new THREE.Float32BufferAttribute(verts, 3));
        if (colorFn) {
            geom.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
        }
        geom.setIndex(indices);
        geom.computeVertexNormals();

        const mat = new THREE.MeshPhongMaterial({
            color: colorFn ? 0xffffff : (opts.color || 0x2d5a3d),
            vertexColors: !!colorFn,
            side: THREE.DoubleSide,
            flatShading: opts.flatShading || false,
            transparent: opts.transparent || false,
            opacity: opts.opacity || 1.0,
        });

        return new THREE.Mesh(geom, mat);
    },

    /** Color ramp: blue (low) -> green -> yellow -> red (high). */
    colorRamp(t) {
        t = Math.max(0, Math.min(1, t));
        let r, g, b;
        if (t < 0.33) {
            const s = t / 0.33;
            r = 0.1; g = 0.2 + s * 0.6; b = 0.8 - s * 0.4;
        } else if (t < 0.66) {
            const s = (t - 0.33) / 0.33;
            r = s * 0.9; g = 0.8; b = 0.4 - s * 0.3;
        } else {
            const s = (t - 0.66) / 0.34;
            r = 0.9 + s * 0.1; g = 0.8 - s * 0.6; b = 0.1;
        }
        return { r, g, b };
    },

    /** Raycast a click on a plane at y=0. */
    raycastPlane(event, canvas, camera) {
        const rect = canvas.getBoundingClientRect();
        const mouse = new THREE.Vector2(
            ((event.clientX - rect.left) / rect.width) * 2 - 1,
            -((event.clientY - rect.top) / rect.height) * 2 + 1
        );
        const raycaster = new THREE.Raycaster();
        raycaster.setFromCamera(mouse, camera);
        const plane = new THREE.Plane(new THREE.Vector3(0, 1, 0), 0);
        const intersection = new THREE.Vector3();
        raycaster.ray.intersectPlane(plane, intersection);
        return intersection;
    }
};
