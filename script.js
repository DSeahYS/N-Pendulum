/**
 * N-Plus Pendulum Simulation
 * Implements generalized Lagrangian dynamics for N-link pendulum.
 */

class NPendulum {
    constructor(n, g = 9.81) {
        this.n = n;
        this.g = g;
        this.t = 0;
        this.startAngle = Math.PI / 2; // Default


        // Initialize state
        // State vector: [theta_1, ..., theta_n, omega_1, ..., omega_n]
        // Angles are relative to vertical down (0).
        this.state = new Float64Array(2 * n);

        // Physical properties (masses and lengths)
        this.m = new Float64Array(n).fill(1.0);
        this.l = new Float64Array(n).fill(1.0);

        // Trail for the last bob
        this.trail = [];
        this.maxTrailLength = 400; // Increased to approx 2-3s at 60fps (assuming multi-step)

        this.reset();
    }

    reset(startAngle = Math.PI / 2) {
        // Initial configuration based on user input
        // We set all angles to the startAngle to create a straight line
        const rad = startAngle * (Math.PI / 180);
        for (let i = 0; i < this.n; i++) {
            this.state[i] = rad;
            // Add a tiny random perturbation to ensure chaos eventually kicks in if perfectly vertical up
            if (Math.abs(rad - Math.PI) < 0.01) {
                this.state[i] += (Math.random() - 0.5) * 0.001;
            }
            this.state[this.n + i] = 0; // Stationary start
        }
        this.trail = [];
        this.t = 0;
    }

    // Solve Ax = b for x using Gaussian elimination
    solveLinearSystem(A, b) {
        const n = this.n;
        // Augment A with b
        // Working with dense matrices for small N (<=5) is fine

        // Create a copy to avoid mutating inputs if they were reused (here we construct them fresh)
        // A is flattened size n*n.

        for (let i = 0; i < n; i++) {
            // Find pivot
            let maxEl = Math.abs(A[i * n + i]);
            let maxRow = i;
            for (let k = i + 1; k < n; k++) {
                if (Math.abs(A[k * n + i]) > maxEl) {
                    maxEl = Math.abs(A[k * n + i]);
                    maxRow = k;
                }
            }

            // Swap rows
            for (let k = i; k < n; k++) {
                const tmp = A[maxRow * n + k];
                A[maxRow * n + k] = A[i * n + k];
                A[i * n + k] = tmp;
            }
            const tmpB = b[maxRow];
            b[maxRow] = b[i];
            b[i] = tmpB;

            // Eliminate
            for (let k = i + 1; k < n; k++) {
                const c = -A[k * n + i] / A[i * n + i];
                for (let j = i; j < n; j++) {
                    if (i === j) {
                        A[k * n + j] = 0;
                    } else {
                        A[k * n + j] += c * A[i * n + j];
                    }
                }
                b[k] += c * b[i];
            }
        }

        // Back substitution
        const x = new Float64Array(n);
        for (let i = n - 1; i >= 0; i--) {
            let sum = 0;
            for (let j = i + 1; j < n; j++) {
                sum += A[i * n + j] * x[j];
            }
            x[i] = (b[i] - sum) / A[i * n + i];
        }
        return x;
    }

    getDerivatives(state) {
        const n = this.n;
        const theta = state.subarray(0, n);
        const omega = state.subarray(n, 2 * n);

        const A = new Float64Array(n * n);
        const b = new Float64Array(n);

        // Precompute mu terms: mu[i][j] = sum(m_k) for k = max(i,j) to n-1 (0-indexed)
        // Let's simplify: A_ij = cos(th_i - th_j) * L_i * L_j * M_ij_coeff
        // transform formulas to 0-indexed.

        // Standard N-pendulum EOM derivation term:
        // M_jk * theta''_k = F_j
        // M_jk = L_j * L_k * cos(th_j - th_k) * sum_{p = max(j,k)}^{N-1} m_p

        for (let j = 0; j < n; j++) {
            for (let k = 0; k < n; k++) {
                let massSum = 0;
                for (let p = Math.max(j, k); p < n; p++) {
                    massSum += this.m[p];
                }
                const cosTerm = Math.cos(theta[j] - theta[k]);
                A[j * n + k] = this.l[j] * this.l[k] * massSum * cosTerm;
            }

            // Force vector terms (RHS)
            // - sum_{k} (sin(th_j - th_k) * omega_k^2 * L_j * L_k * massSum_jk)
            // - g * L_j * sin(th_j) * massSum_j

            let term1 = 0;
            for (let k = 0; k < n; k++) {
                let massSum = 0;
                for (let p = Math.max(j, k); p < n; p++) {
                    massSum += this.m[p];
                }
                term1 += Math.sin(theta[j] - theta[k]) * (omega[k] * omega[k]) * this.l[j] * this.l[k] * massSum;
            }

            let massSumG = 0;
            for (let p = j; p < n; p++) {
                massSumG += this.m[p];
            }
            const term2 = this.g * this.l[j] * Math.sin(theta[j]) * massSumG;

            b[j] = -term1 - term2;
        }

        const alpha = this.solveLinearSystem(A, b);

        const derivatives = new Float64Array(2 * n);
        for (let i = 0; i < n; i++) {
            derivatives[i] = omega[i];
            derivatives[n + i] = alpha[i];
        }
        return derivatives;
    }

    step(dt) {
        // Runge-Kutta 4 Integrator
        const state = this.state;
        const k1 = this.getDerivatives(state);

        const tempState1 = new Float64Array(2 * this.n);
        for (let i = 0; i < 2 * this.n; i++) tempState1[i] = state[i] + k1[i] * dt * 0.5;
        const k2 = this.getDerivatives(tempState1);

        const tempState2 = new Float64Array(2 * this.n);
        for (let i = 0; i < 2 * this.n; i++) tempState2[i] = state[i] + k2[i] * dt * 0.5;
        const k3 = this.getDerivatives(tempState2);

        const tempState3 = new Float64Array(2 * this.n);
        for (let i = 0; i < 2 * this.n; i++) tempState3[i] = state[i] + k3[i] * dt;
        const k4 = this.getDerivatives(tempState3);

        for (let i = 0; i < 2 * this.n; i++) {
            this.state[i] += (dt / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        }

        this.t += dt;
        this.updateTrail();
    }

    getBobPositions() {
        let x = 0, y = 0;
        const positions = [];
        for (let i = 0; i < this.n; i++) {
            x += this.l[i] * Math.sin(this.state[i]);
            y += this.l[i] * Math.cos(this.state[i]);
            positions.push({ x, y });
        }
        return positions;
    }

    updateTrail() {
        const positions = this.getBobPositions();
        const lastBob = positions[this.n - 1];
        this.trail.push(lastBob);
        if (this.trail.length > this.maxTrailLength) {
            this.trail.shift();
        }
    }

    getTotalEnergy() {
        const { T, V } = this.getEnergyComponents();
        return T + V;
    }

    getEnergyComponents() {
        let V = 0;
        let T = 0;

        const n = this.n;
        const theta = this.state.subarray(0, n);
        const omega = this.state.subarray(n, 2 * n);

        for (let i = 0; i < n; i++) {
            let y_i = 0; // Relative to pivot
            let vx_i = 0;
            let vy_i = 0;

            for (let j = 0; j <= i; j++) {
                y_i -= this.l[j] * Math.cos(theta[j]);
                vx_i += this.l[j] * Math.cos(theta[j]) * omega[j];
                vy_i += this.l[j] * -Math.sin(theta[j]) * omega[j];
            }

            V += this.m[i] * this.g * y_i;
            T += 0.5 * this.m[i] * (vx_i * vx_i + vy_i * vy_i);
        }
        return { T, V };
    }

    getLastBobAcceleration() {
        const derivs = this.getDerivatives(this.state);
        // Derivatives are [omega_0..N-1, alpha_0..N-1]
        // We want alpha of last bob (index N-1 in the second half)
        return derivs[this.n + this.n - 1];
    }
}

class RollingGraph {
    constructor(canvasId, color, minVal = -10, maxVal = 10) {
        this.canvas = document.getElementById(canvasId);
        this.ctx = this.canvas.getContext('2d');
        this.color = color;
        this.data = [];
        this.maxDataPoints = 300;
        this.minVal = minVal;
        this.maxVal = maxVal;

        // Handle resizing internally simply
        this.resize();
        window.addEventListener('resize', () => this.resize());
    }

    resize() {
        const rect = this.canvas.parentElement.getBoundingClientRect();
        this.canvas.width = rect.width - 20; // padding
        this.canvas.height = rect.height - 40; // title deduction
    }

    addValue(val) {
        this.data.push(val);
        if (this.data.length > this.maxDataPoints) {
            this.data.shift();
        }
        // Dynamic ranging with some hysteresis
        if (val < this.minVal) this.minVal = val;
        if (val > this.maxVal) this.maxVal = val;
    }

    draw() {
        const w = this.canvas.width;
        const h = this.canvas.height;
        this.ctx.clearRect(0, 0, w, h);

        if (this.data.length < 2) return;

        this.ctx.beginPath();
        this.ctx.lineWidth = 2;
        this.ctx.strokeStyle = this.color;

        const range = this.maxVal - this.minVal || 1;

        for (let i = 0; i < this.data.length; i++) {
            const x = (i / (this.maxDataPoints - 1)) * w;
            // map val to 0..h (inverted y)
            // val = min -> y = h
            // val = max -> y = 0
            const y = h - ((this.data[i] - this.minVal) / range) * h;

            if (i === 0) this.ctx.moveTo(x, y);
            else this.ctx.lineTo(x, y);
        }
        this.ctx.stroke();

        // Text for current val
        this.ctx.fillStyle = '#fff';
        this.ctx.font = '10px monospace';
        this.ctx.fillText(this.data[this.data.length - 1].toFixed(2), w - 40, 10);
    }
}

// UI and Main Loop
const canvas = document.getElementById('simCanvas');
const ctx = canvas.getContext('2d');
const slider = document.getElementById('n-slider');
const nValueLabel = document.getElementById('n-value');
const angleSlider = document.getElementById('angle-slider');
const angleValueLabel = document.getElementById('angle-value');
const trailSlider = document.getElementById('trail-slider');
const trailValueLabel = document.getElementById('trail-value');
const restartBtn = document.getElementById('restart-btn');
const subtitleText = document.getElementById('subtitle-text');
const prevBtn = document.getElementById('prev-sub');
const nextBtn = document.getElementById('next-sub');
const readAllBtn = document.getElementById('read-all-btn');
const modal = document.getElementById('read-all-modal');
const closeModal = document.getElementById('close-modal');
const fullScriptContainer = document.getElementById('full-script');
const transparentTraceCheck = document.getElementById('transparent-trace-check');

let width, height;
let sim;
const physicsStepsPerFrame = 10;
const dt = 0.01; // small time step for stability
const scale = 100; // pixels per meter

// Subtitle Logic
let subIndex = 0;
let subInterval;

function showSubtitle(index) {
    // Wrap around
    if (index < 0) index = SUBTITLES.length - 1;
    if (index >= SUBTITLES.length) index = 0;

    subIndex = index;

    subtitleText.classList.add('fade-out');
    // Using a shorter timeout for snappier manual nav? 
    // Actually better to just swap text if triggered manually, but fade is nice.
    // Let's keep fade for smoothness.
    setTimeout(() => {
        subtitleText.textContent = SUBTITLES[subIndex];
        subtitleText.classList.remove('fade-out');
    }, 200);
}

function nextSubtitle() {
    showSubtitle(subIndex + 1);
}

function prevSubtitle() {
    showSubtitle(subIndex - 1);
}

function startSubCycle() {
    clearInterval(subInterval);
    subInterval = setInterval(nextSubtitle, 6000);
}

function resetCycle() {
    clearInterval(subInterval);
    startSubCycle();
}

// Populate Read All Modal
SUBTITLES.forEach((text, i) => {
    const div = document.createElement('div');
    div.className = 'script-item';
    div.innerHTML = `<strong>${i + 1}.</strong> ${text}`;
    fullScriptContainer.appendChild(div);
});

// Event Listeners for Subtitles
nextBtn.addEventListener('click', () => {
    nextSubtitle();
    resetCycle();
});

prevBtn.addEventListener('click', () => {
    prevSubtitle();
    resetCycle();
});

readAllBtn.addEventListener('click', () => {
    modal.classList.remove('hidden');
    clearInterval(subInterval); // Pause while reading
});

closeModal.addEventListener('click', () => {
    modal.classList.add('hidden');
    startSubCycle(); // Resume
});

// Start subtitle cycle
subtitleText.textContent = SUBTITLES[0];
startSubCycle();

// Graph Instances
let energyGraph, kineticGraph, potentialGraph, velocityGraph, accelGraph;

function resize() {
    width = window.innerWidth;
    height = window.innerHeight;
    canvas.width = width;
    canvas.height = height;
    if (energyGraph) energyGraph.resize();
    if (kineticGraph) kineticGraph.resize();
    if (potentialGraph) potentialGraph.resize();
    if (velocityGraph) velocityGraph.resize();
    if (accelGraph) accelGraph.resize();
}

function initGraphs() {
    energyGraph = new RollingGraph('energyGraph', '#4facfe', -50, 50);
    kineticGraph = new RollingGraph('kineticGraph', '#ff9a9e', 0, 50);
    potentialGraph = new RollingGraph('potentialGraph', '#a18cd1', -50, 0);
    velocityGraph = new RollingGraph('velocityGraph', '#f093fb', -10, 10);
    accelGraph = new RollingGraph('accelGraph', '#84fab0', -20, 20);
}

function initSim() {
    const n = parseInt(slider.value);
    const angle = parseInt(angleSlider.value);

    nValueLabel.textContent = n;
    angleValueLabel.textContent = angle + '°';

    sim = new NPendulum(n);

    // Auto-scale lengths based on N so it fits screen roughly
    // Total length = N units. If N=5, 5 units.
    // We want the whole chain to fit.
    const baseL = 1.0;
    for (let i = 0; i < n; i++) sim.l[i] = baseL;

    sim.reset(angle);

    // Set initial trail length from slider
    sim.maxTrailLength = parseInt(trailSlider.value);
}

function draw() {
    ctx.fillStyle = '#050505';
    ctx.fillRect(0, 0, width, height);

    ctx.save();
    ctx.translate(width / 2, height / 3); // Pivot point

    // Draw Trail
    if (sim.trail.length > 1) {
        ctx.lineCap = 'round';
        ctx.lineJoin = 'round';

        const isTransparent = transparentTraceCheck.checked;

        for (let i = 0; i < sim.trail.length - 1; i++) {
            const p1 = sim.trail[i];
            const p2 = sim.trail[i + 1];

            const alpha = i / sim.trail.length;

            ctx.beginPath();
            ctx.moveTo(p1.x * scale, p1.y * scale);
            ctx.lineTo(p2.x * scale, p2.y * scale);

            if (isTransparent) {
                // Transparent, longer path style
                ctx.strokeStyle = `rgba(0, 242, 254, ${alpha * 0.15})`; // Much lower opacity
                ctx.lineWidth = 1; // Thinner
                ctx.shadowBlur = 0; // No glow
            } else {
                // Original Neon gradient effect
                ctx.strokeStyle = `rgba(0, 242, 254, ${alpha})`;
                ctx.lineWidth = 4 * alpha;
                ctx.shadowBlur = 10 * alpha;
                ctx.shadowColor = '#00f2fe';
            }

            ctx.stroke();
        }
        ctx.shadowBlur = 0; // Reset
    }

    // Draw Pendulum
    const positions = sim.getBobPositions();
    let prevX = 0, prevY = 0;

    ctx.strokeStyle = 'rgba(255, 255, 255, 0.5)';
    ctx.lineWidth = 2;

    positions.forEach((pos, index) => {
        const x = pos.x * scale;
        const y = pos.y * scale;

        // Rod
        ctx.beginPath();
        ctx.moveTo(prevX, prevY);
        ctx.lineTo(x, y);
        ctx.stroke();

        // Bob
        ctx.beginPath();
        ctx.arc(x, y, 8, 0, Math.PI * 2);
        ctx.fillStyle = '#ffffff';
        ctx.fill();

        // Neon Glow on Bob
        ctx.shadowBlur = 15;
        ctx.shadowColor = 'rgba(255, 255, 255, 0.8)';
        ctx.stroke();
        ctx.shadowBlur = 0;

        prevX = x;
        prevY = y;
    });

    ctx.restore();
}

function loop() {
    for (let i = 0; i < physicsStepsPerFrame; i++) {
        sim.step(dt / physicsStepsPerFrame);
    }
    draw();

    // Update Graphs every frame
    // Update Graphs every frame
    if (sim && energyGraph) {
        const { T, V } = sim.getEnergyComponents();

        energyGraph.addValue(T + V);
        kineticGraph.addValue(T);
        potentialGraph.addValue(V);

        // Last bob angular velocity
        velocityGraph.addValue(sim.state[sim.n + sim.n - 1]);

        // Last bob angular acceleration
        accelGraph.addValue(sim.getLastBobAcceleration());

        energyGraph.draw();
        kineticGraph.draw();
        potentialGraph.draw();
        velocityGraph.draw();
        accelGraph.draw();
    }

    requestAnimationFrame(loop);
}

// Event Listeners
window.addEventListener('resize', resize);

slider.addEventListener('input', () => {
    nValueLabel.textContent = slider.value;
});

slider.addEventListener('change', () => {
    initSim();
});

angleSlider.addEventListener('input', () => {
    angleValueLabel.textContent = angleSlider.value + '°';
});

angleSlider.addEventListener('change', () => {
    initSim();
});

restartBtn.addEventListener('click', () => {
    initSim(); // Resets with current slider value
});

transparentTraceCheck.addEventListener('change', () => {
    // Transparency style is handled in draw()
    // We NO LONGER override maxTrailLength here, to respect the user's slider
});

trailSlider.addEventListener('input', () => {
    const val = parseInt(trailSlider.value);
    trailValueLabel.textContent = val;
    if (sim) {
        sim.maxTrailLength = val;
        // If shortening, trim immediately
        if (sim.trail.length > val) {
            sim.trail = sim.trail.slice(sim.trail.length - val);
        }
    }
});

// Start
initGraphs();
resize();
initSim();
loop();
