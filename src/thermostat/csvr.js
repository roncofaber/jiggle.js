// Marsaglia and Tsang (2000), shape a >= 1.
function randGamma(rng, a) {
    const randG = rng.gaussian;
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
        let g, v;
        do { g = randG(); v = 1 + c * g; } while (v <= 0);
        v = v * v * v;
        const u = rng.random();
        if (u < 1 - 0.0331 * g * g * g * g) return d * v;
        if (Math.log(u) < 0.5 * g * g + d * (1 - v + Math.log(v))) return d * v;
    }
}

function sumSquaredGaussians(rng, n) {
    if (n >= 2) return 2 * randGamma(rng, n / 2);
    let sum = 0;
    for (let k = 0; k < n; k++) { const g = rng.gaussian(); sum += g * g; }
    return sum;
}

// Stochastic velocity rescaling (Bussi, Donadio and Parrinello, J. Chem. Phys. 126, 014101, 2007): the factor
// that takes kinetic energy K of nf degrees of freedom one step of length c = exp(-dt / tau) towards kT.
export function rescaleFactor(rng, K, nf, kT, c) {
    if (nf <= 0 || !(K > 0)) return 1;
    const Kt = 0.5 * nf * kT, r = rng.gaussian();
    const Knew = K + (1 - c) * (Kt * (sumSquaredGaussians(rng, nf - 1) + r * r) / nf - K) + 2 * r * Math.sqrt(K * Kt / nf * (1 - c) * c);
    return Knew > 0 ? Math.sqrt(Knew / K) : 0;
}
