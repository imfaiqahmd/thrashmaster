// Thrash mastering desk: all audio maths. Plain functions on Float32Arrays, no libraries.
const DSP = (() => {
  const dB = x => 20 * Math.log10(Math.max(x, 1e-9)), lin = d => Math.pow(10, d / 20);
  const clamp = (x, a, b) => Math.min(b, Math.max(a, x));

  // ---- FFT (in place, radix 2)
  const tw = {};
  function fft(re, im) {
    const n = re.length;
    if (!tw[n]) {
      const c = new Float64Array(n / 2), s = new Float64Array(n / 2), r = new Uint32Array(n), b = Math.log2(n);
      for (let i = 0; i < n / 2; i++) { c[i] = Math.cos(2 * Math.PI * i / n); s[i] = -Math.sin(2 * Math.PI * i / n); }
      for (let i = 0; i < n; i++) r[i] = (r[i >> 1] >> 1) | ((i & 1) << (b - 1));
      tw[n] = { c, s, r };
    }
    const { c, s, r } = tw[n];
    for (let i = 0; i < n; i++) if (r[i] > i) { const j = r[i]; let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    for (let len = 2; len <= n; len <<= 1) {
      const h = len >> 1, st = n / len;
      for (let i = 0; i < n; i += len) for (let j = 0, k = 0; j < h; j++, k += st) {
        const a = i + j, b = a + h, xr = re[b] * c[k] - im[b] * s[k], xi = re[b] * s[k] + im[b] * c[k];
        re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
      }
    }
  }

  // ---- Long-term average spectrum of the loud parts
  function ltas(L, R, sr) {
    const N = 8192, n = L.length, hop = Math.max(N / 2, Math.floor((n - N) / 700)), frames = [];
    const w = new Float64Array(N); for (let i = 0; i < N; i++) w[i] = .5 - .5 * Math.cos(2 * Math.PI * i / N);
    for (let p = 0; p + N <= n; p += hop) { let e = 0; for (let i = 0; i < N; i += 4) e += L[p + i] ** 2 + R[p + i] ** 2; frames.push([p, e]); }
    const mean = frames.reduce((a, f) => a + f[1], 0) / Math.max(1, frames.length);
    const P = new Float64Array(N / 2), re = new Float64Array(N), im = new Float64Array(N);
    for (const [p, e] of frames) {
      if (e < mean * .2) continue;
      for (let i = 0; i < N; i++) { re[i] = L[p + i] * w[i]; im[i] = R[p + i] * w[i]; }
      fft(re, im);
      for (let k = 1; k < N / 2; k++) P[k] += re[k] ** 2 + im[k] ** 2 + re[N - k] ** 2 + im[N - k] ** 2;
    }
    return { P, hz: sr / N };
  }
  const FREQ = Array.from({ length: 59 }, (_, i) => 25 * 2 ** (i / 6)).filter(f => f < 20000);
  function level(s, f, oct) { // mean power density in a window `oct` octaves wide, dB
    const a = f * 2 ** (-oct / 2) / s.hz, b = f * 2 ** (oct / 2) / s.hz;
    let k0 = Math.max(1, Math.round(a)), k1 = Math.min(s.P.length - 1, Math.max(k0, Math.round(b))), t = 0;
    for (let k = k0; k <= k1; k++) t += s.P[k];
    return 10 * Math.log10(t / (k1 - k0 + 1) + 1e-12);
  }
  // line a curve up so its 80 Hz - 8 kHz average is zero
  function centre(c) { let t = 0, n = 0; FREQ.forEach((f, i) => { if (f > 80 && f < 8000) { t += c[i]; n++; } }); return c.map(v => v - t / n); }
  const curve = s => centre(FREQ.map(f => level(s, f, 1 / 3)));

  // Built-in target: published 5 dB/octave fall from 100 Hz to 4 kHz, bent for metal.
  const PTS = [[25, -17], [30, -11], [40, -3], [55, 1.5], [75, 1.5], [100, 0], [200, -6], [320, -10.2], [500, -13], [1000, -17], [2000, -21.2], [3200, -23.6], [4500, -27], [8000, -35], [16000, -47], [20000, -58]];
  const TARGET = centre(FREQ.map(f => { let i = 0; while (i < PTS.length - 2 && f > PTS[i + 1][0]) i++; const [a, x] = PTS[i], [b, y] = PTS[i + 1]; return x + (y - x) * clamp(Math.log(f / a) / Math.log(b / a), 0, 1); }));

  // ---- Biquads
  function bq(type, f, sr, Q, g = 0) {
    const w = 2 * Math.PI * f / sr, c = Math.cos(w), al = Math.sin(w) / (2 * Q), A = Math.pow(10, g / 40); let b, a;
    if (type == 'hp') { b = [(1 + c) / 2, -1 - c, (1 + c) / 2]; a = [1 + al, -2 * c, 1 - al]; }
    else if (type == 'bp') { b = [al, 0, -al]; a = [1 + al, -2 * c, 1 - al]; }
    else { b = [1 + al * A, -2 * c, 1 - al * A]; a = [1 + al / A, -2 * c, 1 - al / A]; }
    return [b[0] / a[0], b[1] / a[0], b[2] / a[0], a[1] / a[0], a[2] / a[0]];
  }
  function run(x, k, out = x) {
    const [b0, b1, b2, a1, a2] = k; let z1 = 0, z2 = 0;
    for (let i = 0; i < x.length; i++) { const v = x[i], y = b0 * v + z1; z1 = b1 * v - a1 * y + z2; z2 = b2 * v - a2 * y; out[i] = y; }
    return out;
  }

  // ---- Loudness, ITU-R BS.1770 with gating
  function lufs(L, R, sr) {
    const w1 = Math.tan(Math.PI * 1681.974450955533 / sr), q1 = .7071752369554196, vh = Math.pow(10, 3.999843853973347 / 20), vb = Math.pow(vh, .4996667741545416), d1 = 1 + w1 / q1 + w1 * w1;
    const A = [(vh + vb * w1 / q1 + w1 * w1) / d1, 2 * (w1 * w1 - vh) / d1, (vh - vb * w1 / q1 + w1 * w1) / d1, 2 * (w1 * w1 - 1) / d1, (1 - w1 / q1 + w1 * w1) / d1];
    const w2 = Math.tan(Math.PI * 38.13547087602444 / sr), q2 = .5003270373238773, d2 = 1 + w2 / q2 + w2 * w2;
    const B = [1, -2, 1, 2 * (w2 * w2 - 1) / d2, (1 - w2 / q2 + w2 * w2) / d2];
    const h = Math.round(sr / 10), m = Math.floor(L.length / h), e = new Float64Array(m);
    for (const x of [L, R]) {
      let p1 = 0, p2 = 0, r1 = 0, r2 = 0;
      for (let j = 0, i = 0; j < m; j++) { let t = 0; for (let k = 0; k < h; k++, i++) {
        const v = x[i], y = A[0] * v + p1; p1 = A[1] * v - A[3] * y + p2; p2 = A[2] * v - A[4] * y;
        const z = y + r1; r1 = -2 * y - B[3] * z + r2; r2 = y - B[4] * z; t += z * z; } e[j] += t / h; }
    }
    const bl = []; for (let j = 0; j + 4 <= m; j++) bl.push((e[j] + e[j + 1] + e[j + 2] + e[j + 3]) / 4);
    const L_ = v => -.691 + 10 * Math.log10(v + 1e-12), avg = a => a.reduce((s, v) => s + v, 0) / Math.max(1, a.length);
    const g1 = bl.filter(v => L_(v) > -70), th = L_(avg(g1)) - 10;
    return L_(avg(g1.filter(v => L_(v) > th)));
  }

  // ---- True peak: 4x interpolation, 12 taps a phase
  const taps = H => [1, 2, 3].map(p => { const h = []; let s = 0; for (let i = 1 - H; i <= H; i++) { const t = p / 4 - i, v = Math.sin(Math.PI * t) / (Math.PI * t) * (.5 + .5 * Math.cos(Math.PI * t / (H + .5))); h.push(v); s += v; } return h.map(v => v / s); });
  const TP = taps(6), FINE = taps(24);
  function peaks(L, R, floor, tab = TP) { // per-sample peak, counting what happens between samples
    const n = L.length, out = new Float32Array(n), [A, B, C] = tab, H = A.length / 2;
    for (const x of [L, R]) for (let i = 0; i < n; i++) {
      const a = Math.abs(x[i]); if (a > out[i]) out[i] = a;
      if (i < H || i > n - H - 2 || Math.max(a, Math.abs(x[i + 1])) < floor) continue;
      let p = 0, q = 0, r = 0; for (let k = 0; k < 2 * H; k++) { const v = x[i - H + 1 + k]; p += v * A[k]; q += v * B[k]; r += v * C[k]; }
      const m = Math.max(Math.abs(p), Math.abs(q), Math.abs(r)); if (m > out[i]) out[i] = m; if (m > out[i + 1]) out[i + 1] = m;
    }
    return out;
  }
  function truePeak(L, R) { let m = 0; for (const x of [L, R]) for (let i = 0; i < x.length; i++) { const a = Math.abs(x[i]); if (a > m) m = a; } const p = peaks(L, R, m * .85, FINE); for (let i = 0; i < p.length; i++) if (p[i] > m) m = p[i]; return dB(m); }

  function analyse(L, R, sr) {
    const l = lufs(L, R, sr), tp = truePeak(L, R); let a = 0, b = 0, c = 0, pk = 0, flat = 0;
    for (let i = 0; i < L.length; i++) { a += L[i] * L[i]; b += R[i] * R[i]; c += L[i] * R[i]; const m = Math.max(Math.abs(L[i]), Math.abs(R[i])); if (m > pk) pk = m; }
    for (let i = 1; i < L.length; i++) if (Math.abs(L[i]) > pk * .985 && Math.abs(L[i] - L[i - 1]) < pk * .001) flat++;
    const s = ltas(L, R, sr);
    return { lufs: l, tp, plr: tp - l, corr: c / Math.sqrt(a * b + 1e-12), clipped: flat / (L.length / sr) > 5, spec: s, curve: curve(s) };
  }

  // ---- Linear-phase EQ from a dB curve, by FFT convolution on both channels at once
  function fir(L, R, sr, gains) {
    const N = 16384, T = 4097, M = N - T + 1, half = (T - 1) / 2, re = new Float64Array(N), im = new Float64Array(N);
    const at = f => { const x = clamp(6 * Math.log2(Math.max(f, 1) / 25), 0, FREQ.length - 1), i = Math.min(FREQ.length - 2, Math.floor(x)); return gains[i] + (gains[i + 1] - gains[i]) * (x - i); };
    for (let k = 0; k <= N / 2; k++) { re[k] = lin(at(k * sr / N)); if (k && k < N / 2) re[N - k] = re[k]; }
    fft(re, im);
    const hr = new Float64Array(N), hi = new Float64Array(N);
    for (let i = 0; i < T; i++) { const j = i - half; hr[i] = re[(j + N) % N] / N * (.5 + .5 * Math.cos(Math.PI * j / (half + 1))); }
    fft(hr, hi);
    const n = L.length, oL = new Float32Array(n), oR = new Float32Array(n);
    for (let p = 0; p < n; p += M) {
      re.fill(0); im.fill(0); const m = Math.min(M, n - p);
      for (let i = 0; i < m; i++) { re[i] = L[p + i]; im[i] = R[p + i]; }
      fft(re, im);
      for (let k = 0; k < N; k++) { const a = re[k] * hr[k] - im[k] * hi[k]; im[k] = -(re[k] * hi[k] + im[k] * hr[k]); re[k] = a; }
      fft(re, im);
      for (let i = 0; i < N; i++) { const q = p + i - half; if (q >= 0 && q < n) { oL[q] += re[i] / N; oR[q] -= im[i] / N; } }
    }
    return [oL, oR];
  }

  // ---- Turn one band down only while it jumps out
  function duck(L, R, sr, f, Q, amt, atk, rel, max) {
    const k = bq('bp', f, sr, Q), bL = run(L, k, new Float32Array(L.length)), bR = run(R, k, new Float32Array(L.length));
    let e = 0; for (let i = 0; i < bL.length; i++) e += bL[i] ** 2 + bR[i] ** 2;
    const thr = 10 * Math.log10(e / bL.length + 1e-12) + 1, a = Math.exp(-1 / (sr * atk)), r = Math.exp(-1 / (sr * rel)), rm = Math.exp(-1 / (sr * .006));
    let v = 0, g = 0, sum = 0, act = 0;
    for (let i = 0; i < bL.length; i++) {
      v = rm * v + (1 - rm) * (bL[i] ** 2 + bR[i] ** 2);
      let want = 0; if (v > 0) { const o = 10 * Math.log10(v + 1e-12) - thr; if (o > 0) want = Math.min(max, o * .66 * amt); }
      const c = want > g ? a : r; g = c * g + (1 - c) * want;
      if (g > .05) { const m = Math.pow(10, -g / 20) - 1; L[i] += m * bL[i]; R[i] += m * bR[i]; }
      if (g > .5) { sum += g; act++; }
    }
    return { avg: act ? sum / act : 0, share: act / bL.length };
  }

  function glue(L, R, sr, amt) {
    const k = bq('hp', 120, sr, .707), n = L.length, sL = run(L, k, new Float32Array(n)), sR = run(R, k, new Float32Array(n));
    let e = 0; for (let i = 0; i < n; i++) e += sL[i] ** 2 + sR[i] ** 2;
    const thr = 10 * Math.log10(e / n + 1e-12), a = Math.exp(-1 / (sr * .03)), r = Math.exp(-1 / (sr * .2)), rm = Math.exp(-1 / (sr * .01)); let v = 0, g = 0, s = 0;
    for (let i = 0; i < n; i++) {
      v = rm * v + (1 - rm) * (sL[i] ** 2 + sR[i] ** 2);
      const o = 10 * Math.log10(v + 1e-12) - thr, want = o > 0 ? Math.min(4, o * .5 * amt) : 0, c = want > g ? a : r;
      g = c * g + (1 - c) * want; s += g; const m = Math.pow(10, -g / 20); L[i] *= m; R[i] *= m;
    }
    return s / n;
  }

  // ---- Four bands squeezed separately, each put back at its old average level: denser, same tone
  function dense(L, R, sr, amt) {
    const n = L.length, oL = new Float32Array(n), oR = new Float32Array(n), xs = [140, 650, 3200], red = [];
    let pL = new Float32Array(n), pR = new Float32Array(n);
    const lp = (x, f) => { const w = 2 * Math.PI * f / sr, c = Math.cos(w), al = Math.sin(w) / 1.414, a0 = 1 + al; return run(x, [(1 - c) / 2 / a0, (1 - c) / a0, (1 - c) / 2 / a0, -2 * c / a0, (1 - al) / a0], new Float32Array(n)); };
    for (let b = 0; b < 4; b++) {
      const qL = b < 3 ? lp(L, xs[b]) : L, qR = b < 3 ? lp(R, xs[b]) : R, bL = new Float32Array(n), bR = new Float32Array(n); let e0 = 0;
      for (let i = 0; i < n; i++) { bL[i] = qL[i] - pL[i]; bR[i] = qR[i] - pR[i]; e0 += bL[i] ** 2 + bR[i] ** 2; }
      const thr = 10 * Math.log10(e0 / n + 1e-12) - 5, a = Math.exp(-1 / (sr * [.025, .015, .01, .006][b])), r = Math.exp(-1 / (sr * [.16, .12, .1, .08][b])), rm = Math.exp(-1 / (sr * [.012, .006, .004, .003][b]));
      let v = 0, g = 0, e1 = 0, s = 0;
      for (let i = 0; i < n; i++) { v = rm * v + (1 - rm) * (bL[i] ** 2 + bR[i] ** 2); const o = 10 * Math.log10(v + 1e-12) - thr, want = o > 0 ? Math.min(12, o * .65 * amt) : 0, c = want > g ? a : r;
        g = c * g + (1 - c) * want; s += g; const m = Math.pow(10, -g / 20); bL[i] *= m; bR[i] *= m; e1 += bL[i] ** 2 + bR[i] ** 2; }
      const mk = Math.sqrt(e0 / (e1 + 1e-12)); red.push(s / n);
      for (let i = 0; i < n; i++) { oL[i] += bL[i] * mk; oR[i] += bR[i] * mk; }
      pL = qL; pR = qR;
    }
    return { L: oL, R: oR, red: red.reduce((x, y) => x + y) / 4 };
  }

  // ---- Drum punch: lift the front edge of hits in the centre, where kick and snare sit
  function punch(M, sr, amt) {
    const fa = Math.exp(-1 / (sr * .003)), sl = Math.exp(-1 / (sr * .06)), at = Math.exp(-1 / (sr * .001)), rl = Math.exp(-1 / (sr * .02)); let f = 0, s = 0, g = 0, hits = 0, on = false;
    for (let i = 0; i < M.length; i++) { const p = M[i] * M[i]; f = fa * f + (1 - fa) * p; s = sl * s + (1 - sl) * p;
      const d = 10 * Math.log10((f + 1e-7) / (s + 1e-7)) - 2, want = d > 0 ? Math.min(amt, d * .8) : 0, c = want > g ? at : rl; g = c * g + (1 - c) * want;
      if (g > amt * .5) { if (!on) hits++; on = true; } else if (g < amt * .15) on = false; M[i] *= Math.pow(10, g / 20); }
    return hits;
  }

  // ---- Gain, soft clip for drum spikes, then look-ahead limiter
  function loud(L, R, sr, gain, ceil) {
    const n = L.length, g = lin(gain), c = lin(ceil), top = c * 1.41, kn = c * .95, rg = top - kn, oL = new Float32Array(n), oR = new Float32Array(n);
    const clip = x => { const a = Math.abs(x); return a <= kn ? x : Math.sign(x) * (kn + rg * Math.tanh((a - kn) / rg)); };
    for (let i = 0; i < n; i++) { oL[i] = clip(L[i] * g); oR[i] = clip(R[i] * g); }
    const p = peaks(oL, oR, c * .6), W = Math.round(sr * .0025), q = new Int32Array(W + 2), rel = Math.exp(-1 / (sr * .06)), box = new Float64Array(W).fill(1);
    let h = 0, t = 0, cap = W + 2, cur = 1, sum = W, bi = 0, red = 0, cnt = 0; // sliding maximum in a ring
    for (let i = 0; i < n + W - 1; i++) {
      const x = i < n ? p[i] : 0;
      while (t > h && (q[(t - 1) % cap] < n ? p[q[(t - 1) % cap]] : 0) <= x) t--;
      q[t % cap] = i; t++; while (q[h % cap] <= i - W) h++;
      const j = q[h % cap], m = j < n ? p[j] : 0, want = m > c ? c / m : 1;
      cur = want < cur ? want : 1 - (1 - cur) * rel; if (cur > want) cur = want;
      sum += cur - box[bi]; box[bi] = cur; bi = (bi + 1) % W;
      const o = i - W + 1; if (o >= 0) { const v = sum / W; oL[o] *= v; oR[o] *= v; if (v < .97) { red -= dB(v); cnt++; } }
    }
    return { L: oL, R: oR, red: cnt ? red / cnt : 0, share: cnt / n };
  }

  // ---- The whole chain. o: {clean, match, weight, bite, tight, fizz, target}, 0..1 or dB
  async function master(L0, R0, sr, before, o, ref, step = async () => {}) {
    const L = L0.slice(), R = R0.slice(), n = L.length, log = [];
    await step('Cutting rumble and ringing notes', .05);
    for (const x of [L, R]) run(x, bq('hp', 28, sr, .707));
    const cuts = [];
    for (let f = 180; f < 7000; f *= 2 ** (1 / 24)) cuts.push([f, level(before.spec, f, 1 / 12) - level(before.spec, f, 1.2)]);
    const picked = [];
    for (const [f, p] of cuts.filter(c => c[1] > 2.5).sort((a, b) => b[1] - a[1])) if (picked.length < 6 && picked.every(q => Math.abs(Math.log2(q.f / f)) > .33)) picked.push({ f, g: -Math.min(7, (p - .5)) * o.clean });
    for (const p of picked) if (p.g < -.3) for (const x of [L, R]) run(x, bq('pk', p.f, sr, 5, p.g));
    log.push({ k: 'cuts', cuts: picked.filter(p => p.g < -.3).sort((a, b) => a.f - b.f) });

    await step('Tightening palm mutes and fizz', .15);
    const mute = o.tight > 0 ? duck(L, R, sr, 150, .8, o.tight, .004, .09, 6) : { avg: 0, share: 0 };
    await step('Tightening palm mutes and fizz', .25);
    const fizz = o.fizz > 0 ? duck(L, R, sr, 7000, .9, o.fizz, .001, .05, 5) : { avg: 0, share: 0 };
    log.push({ k: 'mute', ...mute }, { k: 'fizz', ...fizz });
    const side = new Float32Array(n); for (let i = 0; i < n; i++) side[i] = (L[i] - R[i]) / 2;
    const s2 = run(side, bq('hp', 110, sr, .707), new Float32Array(n)); for (let i = 0; i < n; i++) { const d = s2[i] - side[i]; L[i] += d; R[i] -= d; }

    await step('Balancing the tone', .35);
    const now = curve(ltas(L, R, sr)), tgt = ref || TARGET, raw = FREQ.map((f, i) => { let d = tgt[i] - now[i]; if (f > 9000 && d > 12) d = 0; if (f < 40 && d > 0) d = 0; return d; });
    const eq = FREQ.map((f, i) => { let t = 0, w = 0; for (let j = Math.max(0, i - 2); j <= Math.min(FREQ.length - 1, i + 2); j++) { const u = 3 - Math.abs(i - j); t += raw[j] * u; w += u; }
      const bell = (c, wd) => Math.exp(-(Math.log2(f / c) ** 2) / (2 * wd * wd));
      return clamp(t / w * o.match, -10, f > 9000 ? 5 : 8) + o.weight * bell(75, .6) + o.bite * bell(3000, .6); });
    let [eL, eR] = fir(L, R, sr, eq); log.push({ k: 'eq', eq });

    if (o.voice > 0) { // vocals live in the centre, rhythm guitars at the sides
      await step('Bringing the vocals forward', .45);
      const M = new Float32Array(n), S = new Float32Array(n); for (let i = 0; i < n; i++) { M[i] = (eL[i] + eR[i]) / 2; S[i] = (eL[i] - eR[i]) / 2; }
      run(M, bq('pk', 2600, sr, .8, o.voice)); run(S, bq('pk', 2600, sr, .8, -o.voice * .5)); run(S, bq('pk', 350, sr, .8, -o.voice * .6));
      for (let i = 0; i < n; i++) { eL[i] = M[i] + S[i]; eR[i] = M[i] - S[i]; }
    }
    log.push({ k: 'voice', g: o.voice });
    let hits = 0; const wide = before.corr > .25 ? o.width : Math.min(0, o.width);
    if (o.punch > 0 || wide) {
      await step('Adding drum punch and guitar width', .48);
      const M = new Float32Array(n), S = new Float32Array(n); for (let i = 0; i < n; i++) { M[i] = (eL[i] + eR[i]) / 2; S[i] = (eL[i] - eR[i]) / 2; }
      if (o.punch > 0) hits = punch(M, sr, o.punch);
      if (wide) { const h = run(S, bq('hp', 250, sr, .707), new Float32Array(n)), m = lin(wide) - 1; for (let i = 0; i < n; i++) S[i] += h[i] * m; }
      for (let i = 0; i < n; i++) { eL[i] = M[i] + S[i]; eR[i] = M[i] - S[i]; }
    }
    log.push({ k: 'punch', g: o.punch, hits }, { k: 'width', g: wide, held: wide != o.width });
    if (o.dense > 0) { await step('Making it denser', .52); const d = dense(eL, eR, sr, o.dense); eL = d.L; eR = d.R; log.push({ k: 'dense', avg: d.red }); } else log.push({ k: 'dense', avg: 0 });
    await step('Gluing it together', .57);
    glue(eL, eR, sr, clamp((before.plr - 7) / 6, .15, 1));
    const aim = o.target + .3; let gain = aim - lufs(eL, eR, sr), out, got; const start = gain;
    for (let i = 0; i < 4; i++) {
      await step('Making it loud', .6 + i * .09);
      out = loud(eL, eR, sr, gain, -1.1); got = lufs(out.L, out.R, sr);
      const err = aim - got; if (Math.abs(err) < .25 || gain - start > 5.9) break; if (i < 3) gain = Math.min(start + 6, gain + err * 1.4);
    }
    log.push({ k: 'loud', gain, red: out.red, share: out.share, short: o.target - got });
    await step('Checking the result', .95);
    const after = analyse(out.L, out.R, sr);
    if (after.tp > -1) { const m = lin(-1 - after.tp); for (let i = 0; i < n; i++) { out.L[i] *= m; out.R[i] *= m; } after.lufs += -1 - after.tp; after.tp = -1; }
    let t = 0, c = 0; FREQ.forEach((f, i) => { if (f > 45 && f < 12000) { t += Math.abs(after.curve[i] - before.curve[i]); c++; } });
    return { L: out.L, R: out.R, after, log, moved: t / c };
  }

  // ---- A made-up riff with a deliberately muddy mix, so the desk opens with something on it
  function demo(sr) {
    const bpm = 176, s = 60 / bpm / 4, bars = 8, n = Math.round(sr * s * 16 * bars), L = new Float32Array(n), R = new Float32Array(n);
    let sd = 7; const rnd = () => (sd = (sd * 16807) % 2147483647) / 1073741823.5 - 1;
    const E = 82.41, riffs = [[0, 0, 0, 6, 0, 0, 5, 0, 0, 0, 0, 3, 0, 0, 1, 0], [0, 0, 0, 7, 0, 0, 8, 0, 0, 0, 0, 5, 6, 0, 3, 1]], open = new Set([3, 6, 11, 14, 12, 15]);
    for (let side = 0; side < 2; side++) { const x = side ? R : L, det = side ? 1.003 : .998, y = new Float32Array(n); let lp = 0;
      for (let b = 0; b < bars; b++) for (let k = 0; k < 16; k++) {
        const nt = riffs[b % 4 == 3 ? 1 : 0][k], f = E * 2 ** (nt / 12) * det, at = Math.round((b * 16 + k) * s * sr) + (side ? 130 : 0), op = nt > 0, len = Math.round(s * sr * .97), dec = op ? 3 : 22;
        for (let i = 0; i < len && at + i < n; i++) { const t = i / sr, ph = f * t, ph2 = f * 1.4983 * t, en = Math.exp(-dec * t) * Math.min(1, i / 60) * Math.min(1, (len - i) / 200);
          y[at + i] += Math.tanh(7 * en * (((ph % 1) - .5) + .8 * ((ph2 % 1) - .5) + rnd() * .04 * Math.exp(-90 * t))) * (.35 + .65 * Math.min(1, en * 1.6)); }
      }
      run(y, bq('hp', 75, sr, .7)); run(y, bq('pk', 230, sr, .9, 8)); run(y, bq('pk', 850, sr, 1, -5)); run(y, bq('pk', 3500, sr, 6, 7));
      for (let i = 0; i < n; i++) { lp += .42 * (y[i] - lp); x[i] = lp * .2; } }
    for (let b = 0; b < bars; b++) for (let k = 0; k < 16; k++) { const at = Math.round((b * 16 + k) * s * sr), nt = riffs[b % 4 == 3 ? 1 : 0][k];
      const add = (len, fn) => { for (let i = 0; i < len * sr && at + i < n; i++) { const v = fn(i / sr); L[at + i] += v; R[at + i] += v; } };
      add(s, t => .2 * Math.sin(2 * Math.PI * E / 2 * 2 ** (nt / 12) * t) * Math.min(1, t * 300) * Math.min(1, (s - t) * 200) + .05 * Math.sin(2 * Math.PI * E * 2 ** (nt / 12) * t) * Math.exp(-6 * t));
      if (k % 4 == 0 || (b % 2 && k % 2 == 0)) add(.16, t => .5 * Math.sin(2 * Math.PI * (52 * t - 5 * Math.exp(-28 * t))) * Math.exp(-20 * t) + .08 * rnd() * Math.exp(-320 * t));
      if (k % 8 == 4) add(.2, t => .3 * Math.sin(2 * Math.PI * 205 * t) * Math.exp(-28 * t) + .3 * rnd() * Math.exp(-21 * t));
      if (k % 2 == 0) { let p = 0; add(.12, t => { const w = rnd(), v = w - p; p = w; return .055 * v * Math.exp(-(k % 4 ? 40 : 22) * t); }); }
    }
    let pk = 0; for (let i = 0; i < n; i++) pk = Math.max(pk, Math.abs(L[i]), Math.abs(R[i])); for (let i = 0; i < n; i++) { L[i] *= .7 / pk; R[i] *= .7 / pk; }
    return [L, R];
  }

  // ---- Files
  function wav24(L, R, sr) {
    const n = L.length, b = new Uint8Array(44 + n * 6), d = new DataView(b.buffer), t = (o, s) => { for (let i = 0; i < s.length; i++) b[o + i] = s.charCodeAt(i); };
    t(0, 'RIFF'); d.setUint32(4, 36 + n * 6, true); t(8, 'WAVEfmt '); d.setUint32(16, 16, true); d.setUint16(20, 1, true); d.setUint16(22, 2, true); d.setUint32(24, sr, true); d.setUint32(28, sr * 6, true); d.setUint16(32, 6, true); d.setUint16(34, 24, true); t(36, 'data'); d.setUint32(40, n * 6, true);
    for (let i = 0, o = 44; i < n; i++) for (const x of [L, R]) { const v = Math.round(clamp(x[i], -1, 1) * 8388607); b[o++] = v; b[o++] = v >> 8; b[o++] = v >> 16; }
    return b;
  }
  function zip(name, data) { // one stored file
    const T = new Uint32Array(256).map((_, i) => { for (let k = 0; k < 8; k++) i = i & 1 ? 0xEDB88320 ^ (i >>> 1) : i >>> 1; return i; });
    let c = -1; for (let i = 0; i < data.length; i++) c = T[(c ^ data[i]) & 255] ^ (c >>> 8); c = (c ^ -1) >>> 0;
    const nm = new TextEncoder().encode(name), sz = data.length, h = new DataView(new ArrayBuffer(30)), e = new DataView(new ArrayBuffer(46)), z = new DataView(new ArrayBuffer(22));
    h.setUint32(0, 0x04034b50, true); h.setUint16(4, 20, true); h.setUint16(6, 0x800, true); h.setUint16(12, 0x21, true); h.setUint32(14, c, true); h.setUint32(18, sz, true); h.setUint32(22, sz, true); h.setUint16(26, nm.length, true);
    e.setUint32(0, 0x02014b50, true); e.setUint16(4, 20, true); e.setUint16(6, 20, true); e.setUint16(8, 0x800, true); e.setUint16(14, 0x21, true); e.setUint32(16, c, true); e.setUint32(20, sz, true); e.setUint32(24, sz, true); e.setUint16(28, nm.length, true);
    z.setUint32(0, 0x06054b50, true); z.setUint16(8, 1, true); z.setUint16(10, 1, true); z.setUint32(12, 46 + nm.length, true); z.setUint32(16, 30 + nm.length + sz, true);
    return new Blob([h, nm, data, e, nm, z]);
  }
  return { FREQ, TARGET, analyse, master, demo, wav24, zip, lufs, truePeak, lin, dB };
})();
if (typeof module != 'undefined') module.exports = DSP;
