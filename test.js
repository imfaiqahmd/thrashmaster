// Run with: node test.js
const D = require('./dsp.js'), assert = require('assert');
(async () => {
  const sr = 44100, s = Float32Array.from({ length: sr * 5 }, (_, i) => D.lin(-23) * Math.sin(2 * Math.PI * 997 * i / sr));
  assert(Math.abs(D.lufs(s, s, sr) + 23) < .1, 'loudness meter is off');
  const [L, R] = D.demo(sr), before = D.analyse(L, R, sr);
  for (const target of [-12, -9.5, -7.5]) {
    const m = await D.master(L, R, sr, before, { clean: .9, match: .9, voice: 4, tight: .8, fizz: .6, bite: 1, weight: .5, punch: 3, width: 2, dense: .6, target });
    assert(m.after.tp <= -.99, 'peaks too high'); assert(Math.abs(m.after.lufs - target) < 1, 'missed loudness');
    assert(m.moved > 3, 'barely changed a muddy mix');
    console.log(`target ${target}: got ${m.after.lufs.toFixed(1)} LUFS, peak ${m.after.tp.toFixed(1)} dBTP`);
  }
  console.log('All good');
})().catch(e => { console.error(e); process.exit(1); });
