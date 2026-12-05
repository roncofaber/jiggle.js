// Windowed histograms with O(bins) updates and exact current-window means. A weight, if given, bins each
// particle with weight(store, i) instead of 1 (a charge profile, say).
export class RollingProfile {
    constructor({ width, bin, window, groups, axis = 'x', classify, weight = null }) {
        this.width    = width;
        this.bin      = bin;
        this.groups   = groups;
        this.axis     = axis;
        this.classify = classify;
        this.weight   = weight;
        this.bins     = Math.ceil(width / bin);
        this.setWindow(window);
    }

    setWindow(window) {
        this.window  = window;
        this._cursor = 0;
        this._filled = 0;
        this._buffer = {};
        this._sums   = {};
        for (const group of this.groups) {
            this._buffer[group] = new Float64Array(window * this.bins);
            this._sums[group]   = new Float64Array(this.bins);
        }
    }

    push(hists) {
        const offset = this._cursor * this.bins;
        for (const group of this.groups) {
            const hist   = hists[group];
            const buffer = this._buffer[group];
            const sums   = this._sums[group];
            for (let b = 0; b < this.bins; b++) {
                sums[b] += hist[b] - buffer[offset + b];
                buffer[offset + b] = hist[b];
            }
        }
        this._cursor = (this._cursor + 1) % this.window;
        this._filled = Math.min(this._filled + 1, this.window);
    }

    // indices, if given, limits the scan to those store slots; the histograms are reused between calls.
    sample(store, indices = null) {
        if (!this._hists) {
            this._hists = {};
            for (const group of this.groups) this._hists[group] = new Float64Array(this.bins);
        }
        const hists = this._hists;
        for (const group of this.groups) hists[group].fill(0);
        const positions = store[this.axis];
        const n = indices ? indices.length : store.count;
        for (let k = 0; k < n; k++) {
            const i = indices ? indices[k] : k;
            const group = this.classify(store, i);
            if (group === null) continue;
            const position = positions[i];
            if (!(position >= 0 && position < this.width)) continue;
            hists[group][Math.floor(position / this.bin)] += this.weight ? this.weight(store, i) : 1;
        }
        this.push(hists);
    }

    mean(group) {
        const sums = this._sums[group];
        const out  = new Float64Array(this.bins);
        for (let b = 0; b < this.bins; b++) out[b] = sums[b] / (this._filled || 1);
        return out;
    }

    // The mean per unit area: span is the box length across the binned axis (the height for an x profile).
    density(group, span) {
        const out = this.mean(group), last = this.bins - 1;
        for (let b = 0; b < last; b++) out[b] /= this.bin * span;
        out[last] /= (this.width - last * this.bin) * span;
        return out;
    }
}
