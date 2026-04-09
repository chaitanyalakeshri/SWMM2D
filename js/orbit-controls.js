/**
 * Minimal orbit controls for Three.js.
 * Supports rotate (left-drag), zoom (scroll), pan (right-drag).
 */
class SimpleOrbitControls {
    constructor(camera, domElement) {
        this.camera = camera;
        this.domElement = domElement;
        this.target = new THREE.Vector3(0, 0, 0);

        this.spherical = new THREE.Spherical();
        this.sphericalDelta = new THREE.Spherical();
        this.panOffset = new THREE.Vector3();
        this.scale = 1;

        this.rotateSpeed = 0.8;
        this.zoomSpeed = 1.2;
        this.panSpeed = 0.5;

        this.minDistance = 1;
        this.maxDistance = 500;
        this.minPolarAngle = 0.05;
        this.maxPolarAngle = Math.PI - 0.05;

        this._isDragging = false;
        this._button = -1;
        this._lastMouse = { x: 0, y: 0 };

        this._onMouseDown = this._onMouseDown.bind(this);
        this._onMouseMove = this._onMouseMove.bind(this);
        this._onMouseUp = this._onMouseUp.bind(this);
        this._onWheel = this._onWheel.bind(this);
        this._onContextMenu = (e) => e.preventDefault();

        domElement.addEventListener('mousedown', this._onMouseDown);
        domElement.addEventListener('mousemove', this._onMouseMove);
        domElement.addEventListener('mouseup', this._onMouseUp);
        domElement.addEventListener('mouseleave', this._onMouseUp);
        domElement.addEventListener('wheel', this._onWheel, { passive: false });
        domElement.addEventListener('contextmenu', this._onContextMenu);

        // Initialize spherical from camera position
        const offset = new THREE.Vector3().copy(this.camera.position).sub(this.target);
        this.spherical.setFromVector3(offset);
    }

    _onMouseDown(e) {
        this._isDragging = true;
        this._button = e.button;
        this._lastMouse.x = e.clientX;
        this._lastMouse.y = e.clientY;
    }

    _onMouseMove(e) {
        if (!this._isDragging) return;
        const dx = e.clientX - this._lastMouse.x;
        const dy = e.clientY - this._lastMouse.y;
        this._lastMouse.x = e.clientX;
        this._lastMouse.y = e.clientY;

        const rect = this.domElement.getBoundingClientRect();

        if (this._button === 0) {
            // Rotate
            this.sphericalDelta.theta -= 2 * Math.PI * dx / rect.width * this.rotateSpeed;
            this.sphericalDelta.phi -= 2 * Math.PI * dy / rect.height * this.rotateSpeed;
        } else if (this._button === 2) {
            // Pan
            const distance = this.spherical.radius;
            const fov = this.camera.fov * Math.PI / 180;
            const panY = 2 * distance * Math.tan(fov / 2) * dy / rect.height;
            const panX = 2 * distance * Math.tan(fov / 2) * this.camera.aspect * dx / rect.width;

            const right = new THREE.Vector3().setFromMatrixColumn(this.camera.matrix, 0);
            const up = new THREE.Vector3().setFromMatrixColumn(this.camera.matrix, 1);

            this.panOffset.addScaledVector(right, -panX * this.panSpeed);
            this.panOffset.addScaledVector(up, panY * this.panSpeed);
        }
    }

    _onMouseUp() {
        this._isDragging = false;
        this._button = -1;
    }

    _onWheel(e) {
        e.preventDefault();
        if (e.deltaY > 0) this.scale /= this.zoomSpeed;
        else this.scale *= this.zoomSpeed;
    }

    update() {
        this.spherical.theta += this.sphericalDelta.theta;
        this.spherical.phi += this.sphericalDelta.phi;
        this.spherical.phi = Math.max(this.minPolarAngle, Math.min(this.maxPolarAngle, this.spherical.phi));
        this.spherical.radius *= this.scale;
        this.spherical.radius = Math.max(this.minDistance, Math.min(this.maxDistance, this.spherical.radius));

        this.target.add(this.panOffset);

        const offset = new THREE.Vector3().setFromSpherical(this.spherical);
        this.camera.position.copy(this.target).add(offset);
        this.camera.lookAt(this.target);

        this.sphericalDelta.set(0, 0, 0);
        this.panOffset.set(0, 0, 0);
        this.scale = 1;
    }

    dispose() {
        this.domElement.removeEventListener('mousedown', this._onMouseDown);
        this.domElement.removeEventListener('mousemove', this._onMouseMove);
        this.domElement.removeEventListener('mouseup', this._onMouseUp);
        this.domElement.removeEventListener('mouseleave', this._onMouseUp);
        this.domElement.removeEventListener('wheel', this._onWheel);
        this.domElement.removeEventListener('contextmenu', this._onContextMenu);
    }
}
