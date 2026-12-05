// Jittered grid: one cell per particle, centres offset by up to 30% of a cell, then shuffled. Avoids the
// overlaps that make a random start blow up a Lennard-Jones system.
export function jitteredGrid(total, width, height, random) {
    const cols  = Math.ceil(Math.sqrt(total * width / height));
    const rows  = Math.ceil(total / cols);
    const cellW = width  / cols;
    const cellH = height / rows;
    const positions = [];
    for (let r = 0; r < rows; r++) {
        for (let c = 0; c < cols; c++) {
            if (positions.length >= total) break;
            positions.push([
                (c + 0.5 + (random() - 0.5) * 0.6) * cellW,
                (r + 0.5 + (random() - 0.5) * 0.6) * cellH,
            ]);
        }
    }
    for (let i = positions.length - 1; i > 0; i--) {
        const j = Math.floor(random() * (i + 1));
        [positions[i], positions[j]] = [positions[j], positions[i]];
    }
    return positions;
}
