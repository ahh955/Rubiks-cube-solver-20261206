// Rubik's Cube solver v4 — symmetry-pruned two-phase + premove jobs.
// Written from scratch in this session. Algorithm: Kociemba two-phase search
// (phase 1 into the G1 subgroup, optimal phase 2 per leaf), strengthened with
// D4h symmetry pruning (conjugated twist/flip tables), a depth-6 suffix
// dictionary, a radius-7 "near" table, and v1-style premove jobs (solutions
// whose last move is a side-face quarter turn, found by searching the
// pre-multiplied cube). No public solver code was read or copied; the cube
// model is derived from facelet geometry, all tables are built at startup
// by BFS. Deterministic: budgets are node counts only, never wall clock.
import fs from 'node:fs';

// ---------- geometric cubie model ----------
const FACES = 'URFDLB';
// Outward normals for U,R,F,D,L,B.
const NORM = [[0, 1, 0], [1, 0, 0], [0, 0, 1], [0, -1, 0], [-1, 0, 0], [0, 0, -1]];
// geo[i] = [x,y,z, nx,ny,nz] of facelet i (Kociemba order U,R,F,D,L,B, row-major).
const geo = [];
const gidx = new Map();
for (let f = 0; f < 6; f++) for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) {
  const p = f === 0 ? [c - 1, 1, r - 1] : f === 1 ? [1, 1 - r, 1 - c] : f === 2 ? [c - 1, 1 - r, 1]
    : f === 3 ? [c - 1, -1, 1 - r] : f === 4 ? [-1, 1 - r, c - 1] : [1 - c, 1 - r, -1];
  const g = [...p, ...NORM[f]];
  gidx.set(g.join(), geo.length);
  geo.push(g);
}
const CN = ['URF', 'UFL', 'ULB', 'UBR', 'DFR', 'DLF', 'DBL', 'DRB'];
const EN = ['UR', 'UF', 'UL', 'UB', 'DR', 'DF', 'DL', 'DB', 'FR', 'FL', 'BL', 'BR'];
function faceletSlots(names) {
  return names.map(name => {
    const p = [0, 0, 0];
    for (const ch of name) { const n = NORM[FACES.indexOf(ch)]; for (let i = 0; i < 3; i++) p[i] += n[i]; }
    return [...name].map(ch => gidx.get([...p, ...NORM[FACES.indexOf(ch)]].join()));
  });
}
const CF = faceletSlots(CN), EF = faceletSlots(EN);
const SOLVED = [...FACES].flatMap(x => Array(9).fill(x));
function identity() {
  return { cp: Uint8Array.from({ length: 8 }, (_, i) => i), co: new Uint8Array(8),
           ep: Uint8Array.from({ length: 12 }, (_, i) => i), eo: new Uint8Array(12) };
}
function decode(a) {
  const q = identity();
  for (let i = 0; i < 8; i++) {
    let o = 0;
    while (!'UD'.includes(a[CF[i][o]])) o++;
    q.co[i] = o;
    const b = a[CF[i][(o + 1) % 3]], c = a[CF[i][(o + 2) % 3]];
    q.cp[i] = CN.findIndex(x => x[1] === b && x[2] === c);
  }
  for (let i = 0; i < 12; i++) {
    const a0 = a[EF[i][0]], a1 = a[EF[i][1]];
    let j = EN.findIndex(x => x[0] === a0 && x[1] === a1);
    if (j < 0) { j = EN.findIndex(x => x[1] === a0 && x[0] === a1); q.eo[i] = 1; }
    q.ep[i] = j;
  }
  return q;
}
function encode(q) {
  const a = SOLVED.slice();
  for (let i = 0; i < 8; i++) for (let k = 0; k < 3; k++) a[CF[i][(k + q.co[i]) % 3]] = CN[q.cp[i]][k];
  for (let i = 0; i < 12; i++) for (let k = 0; k < 2; k++) a[EF[i][k ^ q.eo[i]]] = EN[q.ep[i]][k];
  return a;
}
function mul(a, b) {
  const q = identity();
  for (let i = 0; i < 8; i++) { q.cp[i] = a.cp[b.cp[i]]; q.co[i] = (a.co[b.cp[i]] + b.co[i]) % 3; }
  for (let i = 0; i < 12; i++) { q.ep[i] = a.ep[b.ep[i]]; q.eo[i] = a.eo[b.ep[i]] ^ b.eo[i]; }
  return q;
}
function inv(a) {
  const q = identity();
  for (let i = 0; i < 8; i++) { q.cp[a.cp[i]] = i; q.co[a.cp[i]] = (3 - a.co[i]) % 3; }
  for (let i = 0; i < 12; i++) { q.ep[a.ep[i]] = i; q.eo[a.ep[i]] = a.eo[i]; }
  return q;
}
function sameCube(a, b) {
  return ['cp', 'co', 'ep', 'eo'].every(k => a[k].every((v, i) => v === b[k][i]));
}
// The 18 quarter-turn moves, derived by rotating face stickers.
const MP = [];
for (let f = 0; f < 6; f++) {
  const axis = NORM[f].findIndex(x => x), sign = NORM[f][axis];
  const perm = geo.map(g => {
    if (g[axis] !== sign) return geo.indexOf(g);
    const rot = v => { const w = v.slice(), u = (axis + 1) % 3, z = (axis + 2) % 3; w[u] = sign * v[z]; w[z] = -sign * v[u]; return w; };
    return gidx.get([...rot(g.slice(0, 3)), ...rot(g.slice(3))].join());
  });
  const a = Array(54);
  for (let i = 0; i < 54; i++) a[perm[i]] = SOLVED[i];
  const q = decode(a);
  MP.push(q, mul(q, q), mul(mul(q, q), q));
}
// G1 moves (quarter turns of U/D + half turns of R/F/L/B), as move indices.
const P2 = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];

// ---------- coordinates ----------
const CHOOSE = Array.from({ length: 13 }, () => new Int32Array(5));
for (let n = 0; n <= 12; n++) { CHOOSE[n][0] = 1; for (let k = 1; k <= 4; k++) CHOOSE[n][k] = n ? CHOOSE[n - 1][k] + CHOOSE[n - 1][k - 1] : 0; }
function tw(q) { let v = 0; for (let i = 0; i < 7; i++) v = v * 3 + q.co[i]; return v; }
function fl(q) { let v = 0; for (let i = 0; i < 11; i++) v = v * 2 + q.eo[i]; return v; }
// Slice coordinate: 494 for solved (all 4 slice edges in the middle layer).
const MASKS = [], MASKRANK = new Int16Array(4096);
for (let m = 0; m < 4096; m++) {
  let k = 0, v = 0;
  for (let i = 0; i < 12; i++) if (m >> i & 1) v += CHOOSE[i][++k];
  if (k === 4) { MASKS[v] = m; MASKRANK[m] = v; }
}
function sl(q) { let m = 0; for (let i = 0; i < 12; i++) if (q.ep[i] >= 8) m |= 1 << i; return 494 - MASKRANK[m]; }
function setTw(q, v) { let s = 0; for (let i = 6; i >= 0; i--) { s += q.co[i] = v % 3; v = v / 3 | 0; } q.co[7] = (3 - s % 3) % 3; }
function setFl(q, v) { let s = 0; for (let i = 10; i >= 0; i--) { s ^= q.eo[i] = v & 1; v >>= 1; } q.eo[11] = s; }
function setSl(q, v) { let a = 0, b = 8; const m = MASKS[494 - v]; for (let i = 0; i < 12; i++) q.ep[i] = m >> i & 1 ? b++ : a++; }
const FACT = [1]; for (let i = 1; i <= 12; i++) FACT[i] = FACT[i - 1] * i;
function rank(a, start, n, base = 0) {
  let v = 0;
  for (let i = 0; i < n - 1; i++) { let k = 0; for (let j = i + 1; j < n; j++) if (a[start + j] < a[start + i]) k++; v = v * (n - i) + k; }
  return v;
}
function unrank(a, start, n, v, base = 0) {
  const left = Array.from({ length: n }, (_, i) => i + base);
  for (let i = 0; i < n; i++) { const f = FACT[n - 1 - i], k = v / f | 0; v %= f; a[start + i] = left.splice(k, 1)[0]; }
}
// Move table: for each coordinate value and each move, the resulting coordinate.
function moveTable(n, moves, set, get) {
  const t = new Uint16Array(n * moves.length), a = identity(), b = identity();
  for (let i = 0; i < n; i++) {
    set(a, i);
    for (let m = 0; m < moves.length; m++) {
      const r = MP[moves[m]];
      for (let j = 0; j < 8; j++) { b.cp[j] = a.cp[r.cp[j]]; b.co[j] = (a.co[r.cp[j]] + r.co[j]) % 3; }
      for (let j = 0; j < 12; j++) { b.ep[j] = a.ep[r.ep[j]]; b.eo[j] = a.eo[r.ep[j]] ^ r.eo[j]; }
      t[i * moves.length + m] = get(b);
    }
  }
  return t;
}
const ALL18 = Array.from({ length: 18 }, (_, i) => i);
const TM = moveTable(2187, ALL18, setTw, tw);
const FM = moveTable(2048, ALL18, setFl, fl);
const SM = moveTable(495, ALL18, setSl, sl);
const CM = moveTable(40320, P2, (q, v) => unrank(q.cp, 0, 8, v), q => rank(q.cp, 0, 8));
const EM = moveTable(40320, P2, (q, v) => unrank(q.ep, 0, 8, v), q => rank(q.ep, 0, 8));
const PM = moveTable(24, P2, (q, v) => unrank(q.ep, 8, 4, v, 8), q => rank(q.ep, 8, 4));
// Pruning table by BFS over a pair of coordinates. Goal state is index 0.
function pdb(a, na, b, nb, nm) {
  const size = na * nb, d = new Uint8Array(size);
  d.fill(255);
  const queue = new Uint32Array(size);
  let head = 0, tail = 1;
  d[0] = 0;
  while (head < tail) {
    const v = queue[head++], x = v / nb | 0, y = v % nb, dep = d[v] + 1;
    for (let m = 0; m < nm; m++) {
      const w = a[x * nm + m] * nb + b[y * nm + m];
      if (d[w] === 255) { d[w] = dep; queue[tail++] = w; }
    }
  }
  if (tail !== size) throw Error('Disconnected PDB ' + tail + '/' + size);
  return d;
}
// Slice coordinate: 0 for solved (it is 494 minus the combination rank of
// the slice-edge positions). G1 membership is twist==0, flip==0, slice==0.
function pdbGoal(a, na, b, nb, nm, goalA, goalB) {
  const size = na * nb, d = new Uint8Array(size);
  d.fill(255);
  const queue = new Uint32Array(size);
  const g = goalA * nb + goalB;
  let head = 0, tail = 1;
  d[g] = 0; queue[0] = g;
  while (head < tail) {
    const v = queue[head++], x = v / nb | 0, y = v % nb, dep = d[v] + 1;
    for (let m = 0; m < nm; m++) {
      const w = a[x * nm + m] * nb + b[y * nm + m];
      if (d[w] === 255) { d[w] = dep; queue[tail++] = w; }
    }
  }
  if (tail !== size) throw Error('Disconnected PDB ' + tail + '/' + size);
  return d;
}
const TS = pdb(TM, 2187, SM, 495, 18);
const FS = pdb(FM, 2048, SM, 495, 18);
const TF = pdb(TM, 2187, FM, 2048, 18);
const CP = pdb(CM, 40320, PM, 24, 10);
const EP = pdb(EM, 40320, PM, 24, 10);

// ---------- self-test (model + tables) ----------
function selfTest() {
  // Move order: 4 quarter turns of any face = identity.
  for (let f = 0; f < 6; f++) {
    let q = identity();
    for (let i = 0; i < 4; i++) q = mul(q, MP[f * 3]);
    if (!sameCube(q, identity())) throw Error('move order f=' + f);
  }
  // encode/decode round trip on a scrambled cube.
  let q = identity();
  for (const m of [0, 4, 8, 10, 12, 17, 1, 3, 7, 11, 14, 15, 2, 5, 6, 9, 13, 16]) q = mul(q, MP[m]);
  if (!sameCube(decode(encode(q)), q)) throw Error('encode/decode round trip');
  if (!sameCube(mul(q, inv(q)), identity())) throw Error('inverse');
  // Pruning tables: solved state distance 0; a single move has distance 1.
  if (TS[0] !== 0 || FS[0] !== 0 || TF[0] !== 0) throw Error('pdb goal');
  // A U move changes nothing in phase-1 coordinates (it is a G1 move in the
  // UD frame): twist=0, flip=0, slice=0.
  const u = mul(identity(), MP[0]);
  if (tw(u) !== 0 || fl(u) !== 0 || sl(u) !== 0) throw Error('U coordinate ' + tw(u) + ',' + fl(u) + ',' + sl(u));
  // After R, twist/flip/slice are non-zero but the tables give distance 1.
  const r = mul(identity(), MP[3]);
  const d1 = Math.max(TS[tw(r) * 495 + sl(r)], FS[fl(r) * 495 + sl(r)], TF[tw(r) * 2048 + fl(r)]);
  if (d1 !== 1) throw Error('R distance ' + d1);
  return true;
}
if (process.argv.includes('--selftest')) {
  console.log('selftest', selfTest());
  process.exit(0);
}

// ---------- D4h symmetry ----------
// The 16 rotations/reflections that preserve the UD axis. A symmetry is a
// 3x3 signed permutation matrix; it permutes the 54 facelets and relabels
// the six faces. Conjugating a cube by a symmetry maps the G1 subgroup to
// itself, so the conjugated cube has the same distance-to-G1; the twist /
// flip tables of the conjugate give extra (often stronger) heuristic values.
function xform(v, mat) { return mat.map(row => row[0] * v[0] + row[1] * v[1] + row[2] * v[2]); }
function faceletPerm(mat) {
  return geo.map(g => gidx.get([...xform(g.slice(0, 3), mat), ...xform(g.slice(3), mat)].join()));
}
// Conjugate a facelet cube by a facelet permutation: stickers move to their
// mapped positions and their colours are relabelled by the induced face map.
function conjugate(a, map) {
  const fm = NORM.map(n => { const k = gidx.get([...n, ...n].join()); return Math.floor(map[k] / 9); });
  const out = Array(54);
  for (let i = 0; i < 54; i++) out[map[i]] = FACES[fm[FACES.indexOf(a[i])]];
  return out;
}
const MATS = [], SYM = [];
for (let swap = 0; swap < 2; swap++) for (const x of [1, -1]) for (const z of [1, -1]) for (const y of [1, -1]) {
  const m = swap ? [[0, 0, x], [0, y, 0], [z, 0, 0]] : [[x, 0, 0], [0, y, 0], [0, 0, z]];
  MATS.push(m); SYM.push(faceletPerm(m));
}
// mt[k][m]: the move that move m becomes when conjugated by symmetry k.
const MT = SYM.map(map => MP.map(move => {
  const a = decode(conjugate(encode(move), map));
  return MP.findIndex(q => JSON.stringify(q) === JSON.stringify(a));
}));
// Coordinate conjugation tables: st/sf/ss give the twist/flip/slice of the
// conjugated cube. so[k][s] is the flip the conjugation induces on a pure
// slice-s cube; the conjugated flip of a general cube is sf[k][f] ^ so[k][s]
// (flip decomposes as an XOR of an intrinsic part and a slice-induced part).
const ST = [], SF = [], SS = [], SO = [];
for (let k = 0; k < 16; k++) {
  ST[k] = new Uint16Array(2187); SF[k] = new Uint16Array(2048);
  SS[k] = new Uint16Array(495); SO[k] = new Uint16Array(495);
  for (let v = 0; v < 2187; v++) { const q = identity(); setTw(q, v); ST[k][v] = tw(decode(conjugate(encode(q), SYM[k]))); }
  for (let v = 0; v < 2048; v++) { const q = identity(); setFl(q, v); SF[k][v] = fl(decode(conjugate(encode(q), SYM[k]))); }
  for (let v = 0; v < 495; v++) {
    const q = identity(); setSl(q, v);
    const a = decode(conjugate(encode(q), SYM[k]));
    SS[k][v] = sl(a); SO[k][v] = fl(a);
  }
}
const GROUP = SYM.map(a => SYM.map(b => SYM.findIndex(c => c.every((v, i) => v === a[b[i]]))));
// Validate the symmetry machinery against a small exhaustive oracle.
function symOracle() {
  let count = 0;
  function check(q) {
    for (let k = 0; k < 16; k++) {
      const a = decode(conjugate(encode(q), SYM[k]));
      if (ST[k][tw(q)] !== tw(a) || (SF[k][fl(q)] ^ SO[k][sl(q)]) !== fl(a) || SS[k][sl(q)] !== sl(a))
        throw Error('Sym coordinate ' + k);
      for (let m = 0; m < 18; m++) {
        if (MT[k][m] < 0 || !sameCube(decode(conjugate(encode(mul(q, MP[m])), SYM[k])), mul(a, MP[MT[k][m]])))
          throw Error('Sym move ' + k + ',' + m);
        count++;
      }
    }
  }
  check(identity());
  for (let m = 0; m < 18; m++) { check(MP[m]); for (let n = 0; n < 18; n++) check(mul(MP[m], MP[n])); }
  let long = identity();
  for (let i = 0; i < 100; i++) { long = mul(long, MP[(i * 13 + i * i) % 18]); check(long); }
  for (let a = 0; a < 16; a++) for (let b = 0; b < 16; b++) if (GROUP[a][b] < 0) throw Error('Sym group');
  return count;
}
if (process.argv.includes('--oracle')) {
  console.log('symmetry oracle passed', symOracle(), 'move conjugations; group closed');
  process.exit(0);
}
// Heuristic: max of the three phase-1 tables plus the twist/flip table of
// one conjugated copy (symmetry 8 swaps the x and z axes). The conjugated
// value is stronger than the plain one ~28% of the time, which is what
// buys depth 13. (A second conjugate, symmetry 12, was tested and adds
// nothing: it never changes a pruning decision, because the twist/flip
// table is insensitive to the y sign that distinguishes it from 8.)
function h1(t, f, s) {
  return Math.max(TS[t * 495 + s], FS[f * 495 + s], TF[t * 2048 + f],
    TF[ST[8][t] * 2048 + (SF[8][f] ^ SO[8][s])]);
}
function h2(c, e, s) { return Math.max(CP[c * 24 + s], EP[e * 24 + s]); }

// Which symmetry gives the strongest conjugated heuristic? Report the
// distribution over random states (dev tool, not used at runtime).
if (process.argv.includes('--analyze')) {
  const hist = Array.from({ length: 16 }, () => [0, 0, 0]);
  for (let i = 0; i < 10000; i++) {
    const t = i * 739 % 2187, f = i * 533 % 2048, s = i * 233 % 495, b = TF[t * 2048 + f];
    for (let k = 0; k < 16; k++) {
      const h = TF[ST[k][t] * 2048 + (SF[k][f] ^ SO[k][s])];
      hist[k][Math.sign(h - b) + 1]++;
    }
  }
  console.log(hist);
  process.exit(0);
}

// ---------- depth-6 suffix dictionary ----------
// Enumerates every phase-1 suffix of length <= 6 from the solved state,
// keyed by its (twist, flip, slice) triple. During the search, when the
// remaining phase-1 depth is <= 6, the dictionary yields the suffixes
// directly instead of recursing. A suffix is stored as a base-18 code of
// its INVERSE moves (so applying the decoded moves from the current state
// reaches G1). Depths 1..5 live in Maps; depth 6 lives in a flat hash table
// (too many entries for a Map).
const suffix = Array.from({ length: 6 }, () => new Map());
const POW18 = [1, 18, 324, 5832, 104976, 1889568, 34012224];
const SK = new Uint32Array(1 << 21), SH = new Uint32Array(1 << 21);
const SC = new Uint32Array(1 << 22), SN = new Uint32Array(1 << 22);
let suffixCount = 0;
function suffixSlot(key) {
  let h = key ^ (key >>> 16);
  h = Math.imul(h, 0x7feb352d); h ^= h >>> 15;
  let i = h & ((1 << 21) - 1);
  while (SK[i] && SK[i] !== key + 1) i = (i + 1) & ((1 << 21) - 1);
  return i;
}
function suffixList(t, f, s, d) {
  const key = (t * 2048 + f) * 495 + s;
  if (d < 6) return suffix[d].get(key);
  const slot = suffixSlot(key);
  let i = SH[slot];
  if (!i) return undefined;
  const list = [];
  while (i) { list.push(SC[i]); i = SN[i]; }
  return list.sort((a, b) => a - b);
}
function buildSuffix(t, f, s, depth, code, next) {
  if (depth === 6) {
    const key = (t * 2048 + f) * 495 + s, slot = suffixSlot(key);
    SK[slot] = key + 1;
    const i = ++suffixCount;
    if (i >= SC.length) throw Error('Suffix capacity');
    SC[i] = code; SN[i] = SH[slot]; SH[slot] = i;
    return;
  }
  if (depth) {
    const key = (t * 2048 + f) * 495 + s, old = suffix[depth].get(key);
    if (old) old.push(code); else suffix[depth].set(key, [code]);
  }
  for (let m = 0; m < 18; m++) {
    const face = m / 3 | 0;
    if (!depth && (face === 0 || face === 3 || m % 3 === 1)) continue;
    if (depth && (face === next || (face >= 3 && next === face - 3))) continue;
    const nt = TM[t * 18 + m], nf = FM[f * 18 + m], ns = SM[s * 18 + m];
    if (!nt && !nf && !ns) continue;
    buildSuffix(nt, nf, ns, depth + 1, ((m / 3 | 0) * 3 + 2 - m % 3) * POW18[depth] + code, face);
  }
}
buildSuffix(0, 0, 0, 0, 0, -1);
for (let d = 1; d <= 5; d++) for (const a of suffix[d].values()) a.sort((a, b) => a - b);

// ---------- radius-7 "near" table ----------
// Canonical key of a phase-1 state under twist symmetry: the twist is
// replaced by the smallest twist in its symmetry orbit, and the (flip,
// slice) pair by the smallest such pair among the symmetries attaining
// that twist. BFS from the solved state over these keys, radius 7, marks
// every state within 7 moves of G1. The search uses it to prune states
// that cannot reach G1 in the remaining depth (the heuristic alone is a
// lower bound and lets some such states through).
const twistRep = [], twistRank = new Int16Array(2187), twistSym = [];
for (let t = 0; t < 2187; t++) {
  let v = 2187;
  for (let k = 0; k < 16; k++) v = Math.min(v, ST[k][t]);
  if (v === t) { twistRank[t] = twistRep.length; twistRep.push(t); }
  twistSym[t] = [];
  for (let k = 0; k < 16; k++) if (ST[k][t] === v) twistSym[t].push(k);
}
function nearKey(t, f, s) {
  let v = Infinity;
  const ks = twistSym[t];
  for (let j = 0; j < ks.length; j++) {
    const k = ks[j], w = (SF[k][f] ^ SO[k][s]) * 495 + SS[k][s];
    if (w < v) v = w;
  }
  return twistRank[ST[ks[0]][t]] * 2048 * 495 + v;
}
const near = new Uint8Array(Math.ceil(twistRep.length * 2048 * 495 / 8));
function markNear(v) { const i = v >>> 3, b = 1 << (v & 7); if (near[i] & b) return false; near[i] |= b; return true; }
const nearQueue = new Uint32Array(1 << 19);
let nearTail = 1, nearHead = 0, nearCount = 1;
markNear(0);
for (let depth = 0; depth < 7; depth++) {
  const end = nearTail;
  while (nearHead < end) {
    const v = nearQueue[nearHead++], s = v % 495, u = (v - s) / 495, f = u % 2048, t = twistRep[(u - f) / 2048];
    for (let m = 0; m < 18; m++) {
      const w = nearKey(TM[t * 18 + m], FM[f * 18 + m], SM[s * 18 + m]);
      if (markNear(w)) {
        nearCount++;
        if (depth < 6) { if (nearTail === nearQueue.length) throw Error('Near capacity'); nearQueue[nearTail++] = w; }
      }
    }
  }
}
function within7(t, f, s) { const v = nearKey(t, f, s); return near[v >>> 3] >> (v & 7) & 1; }
if (process.argv.includes('--stats')) {
  console.log('near7 states', nearCount, 'radius6 sequences', suffixCount,
    suffix.map(m => [m.size, [...m.values()].reduce((a, b) => a + b.length, 0)]), process.memoryUsage());
  process.exit(0);
}

// ---------- views ----------
// Three rotations of the whole cube (identity, and two 90-degree turns that
// move the UD axis), each used as-is and inverted: 6 views. Searching the
// inverse cube finds solutions that read backwards in the original frame.
function rotVec(v, axis, sign) {
  const w = v.slice(), u = (axis + 1) % 3, z = (axis + 2) % 3;
  w[u] = sign * v[z]; w[z] = -sign * v[u];
  return w;
}
const VIEWS = [
  faceletPerm([[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
  faceletPerm([[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
  faceletPerm([[1, 0, 0], [0, 0, 1], [0, -1, 0]]),
];
// viewMove[a][m]: the view-frame move that original-frame move m becomes
// under view a. Mapping a view-frame solution back uses indexOf.
const VIEWMOVE = VIEWS.map(map => MP.map(move => MP.findIndex(q => sameCube(q, decode(conjugate(encode(move), map))))));

// Combine adjacent same-face moves in a sequence; cancel opposite pairs.
function norm(seq) {
  const a = seq.slice();
  let changed = true;
  while (changed) {
    changed = false;
    for (let i = 0; i < a.length; i++) {
      let j = i + 1;
      if (j < a.length && Math.floor(a[i] / 3) !== Math.floor(a[j] / 3) && Math.floor(a[i] / 3) % 3 === Math.floor(a[j] / 3) % 3) j++;
      if (j < a.length && Math.floor(a[i] / 3) === Math.floor(a[j] / 3)) {
        const p = (a[i] % 3 + a[j] % 3 + 2) % 4, f = a[i] / 3 | 0;
        a.splice(j, 1);
        if (p) a[i] = f * 3 + p - 1; else a.splice(i, 1);
        changed = true;
        break;
      }
    }
  }
  return a;
}
function forbidden(face, last) { return face === last || (last >= 3 && face === last - 3); }

// ---------- search ----------
const path1 = new Int8Array(32), path2 = new Int8Array(32);
let totalNodes = 0, p1Nodes = 0, p2Nodes = 0, leafCount = 0;
const MAXDEPTH = 13;
const BUDGET = Number((process.argv.find(x => x.startsWith('--budget=')) || '').split('=')[1] || 7000000);
// A job searches one (possibly pre-multiplied) view of one cube.
// pre = -1 for a plain job, else the view-frame move that must be appended
// to the solution (the premove); a premove job therefore has to beat
// best.length - 1 with its own search, reserving one move for the premove.
function solveView(job, allow) {
  const owner = job.owner, root = job.cube, reserve = job.pre >= 0 ? 1 : 0;
  const effBest = () => owner.best.length - reserve;
  let used = 0, call2 = 0, cut = false;
  const prefixA = new Uint8Array(20), prefixB = new Uint8Array(20);
  let permA = new Uint8Array(20), permB = new Uint8Array(20);
  function dfs2(c, e, s, d, last, ply) {
    if (++used > allow || ++call2 > 30000) { cut = true; return false; }
    p2Nodes++;
    if (h2(c, e, s) > d) return false;
    if (!d) return c === 0 && e === 0 && s === 0;
    for (let j = 0; j < 10; j++) {
      const m = P2[j], f = m / 3 | 0;
      if (forbidden(f, last)) continue;
      path2[ply] = m;
      if (dfs2(CM[c * 10 + j], EM[e * 10 + j], PM[s * 10 + j], d - 1, f, ply + 1)) return true;
      if (cut) return false;
    }
    return false;
  }
  function leaf(ply, last, start = 0, prefix = null) {
    used += 25; leafCount++;
    if (prefix) permA.set(prefix);
    else { permA.set(root.cp); permA.set(root.ep, 8); }
    for (let i = start; i < ply; i++) {
      const m = MP[path1[i]];
      for (let j = 0; j < 8; j++) permB[j] = permA[m.cp[j]];
      for (let j = 0; j < 12; j++) permB[8 + j] = permA[8 + m.ep[j]];
      const z = permA; permA = permB; permB = z;
    }
    const max = Math.min(18, effBest() - 1 - ply), s = rank(permA, 16, 4), c = rank(permA, 0, 8);
    if (CP[c * 24 + s] > max) return;
    const e = rank(permA, 8, 8);
    call2 = 0;
    for (let d = h2(c, e, s); d <= max; d++) {
      cut = false;
      if (dfs2(c, e, s, d, last, 0)) {
        let seq = [...path1.slice(0, ply), ...path2.slice(0, d)];
        if (job.pre >= 0) seq.push(job.pre);
        seq = seq.map(m => VIEWMOVE[job.axis].indexOf(m));
        if (job.inverse) seq = seq.reverse().map(m => (m / 3 | 0) * 3 + 2 - m % 3);
        seq = norm(seq);
        if (seq.length < owner.best.length) {
          let q0 = owner.cube;
          for (const m of seq) q0 = mul(q0, MP[m]);
          if (!sameCube(q0, identity())) throw Error('Candidate invalid ' + owner.id);
          owner.best = seq; job.gains++;
          if (process.argv.includes('--audit'))
            console.error(owner.id, 'view', job.axis * 2 + job.inverse, job.pre >= 0 ? 'pre' + job.pre : 'plain',
              'best', seq.length, 'p1', ply, 'nodes', totalNodes + used);
        }
        return;
      }
      if (cut) return;
    }
  }
  function dfs1(t, f, s, d, last, ply) {
    if (++used > allow) return 2;
    p1Nodes++;
    if (d === 7 && !within7(t, f, s)) return 0;
    if (!d) { if (t === 0 && f === 0 && s === 0) { leaf(ply, last); return 1; } return 0; }
    if (t === 0 && f === 0 && s === 0) return 0;
    if (d <= 6) {
      const list = suffixList(t, f, s, d);
      if (!list) return 0;
      prefixA.set(root.cp); prefixA.set(root.ep, 8);
      for (let i = 0; i < ply; i++) {
        const m = MP[path1[i]];
        for (let j = 0; j < 8; j++) prefixB[j] = prefixA[m.cp[j]];
        for (let j = 0; j < 12; j++) prefixB[8 + j] = prefixA[8 + m.ep[j]];
        prefixA.set(prefixB);
      }
      let any = 0;
      for (const code0 of list) {
        let code = code0, face = -1, ok = true;
        for (let j = 0; j < d; j++) {
          const m = code / POW18[d - j - 1] | 0;
          code %= POW18[d - j - 1];
          face = m / 3 | 0;
          if (!j && forbidden(face, last)) { ok = false; break; }
          path1[ply + j] = m;
        }
        if (ok) { leaf(ply + d, face, ply, prefixA); any = 1; if (used > allow) return 2; }
      }
      return any;
    }
    let any = 0;
    for (let m = 0; m < 18; m++) {
      const face = m / 3 | 0;
      if (forbidden(face, last)) continue;
      path1[ply] = m;
      const nt = TM[t * 18 + m], nf = FM[f * 18 + m], ns = SM[s * 18 + m];
      if ((d === 8 && !within7(nt, nf, ns)) || TS[nt * 495 + ns] >= d || FS[nf * 495 + ns] >= d
        || TF[nt * 2048 + nf] >= d || TF[ST[8][nt] * 2048 + (SF[8][nf] ^ SO[8][ns])] >= d) {
        used++; p1Nodes++;
        if (used > allow) return 2;
        continue;
      }
      const r = dfs1(nt, nf, ns, d - 1, face, ply + 1);
      if (r === 2) return 2;
      any |= r;
    }
    return any;
  }
  for (; job.depth <= Math.min(MAXDEPTH, effBest() - 2); job.depth++) {
    const r = dfs1(tw(root), fl(root), sl(root), job.depth, -1, 0);
    if (r === 2) break;
  }
  totalNodes += used;
  return used;
}

// ---------- driver ----------
// Premove moves (view-frame indices): quarter turns of the four side faces.
const PRES = [3, 5, 6, 8, 12, 14, 15, 17];
const input = process.env.MAKEFUN_INPUT_DIR || '/input';
const output = process.env.MAKEFUN_OUTPUT_DIR || '/output';
const ids = fs.readdirSync(input).filter(x => fs.existsSync(input + '/' + x + '/cube.txt')).sort();
const cubes = ids.map(id => {
  const a = fs.readFileSync(input + '/' + id + '/cube.txt', 'utf8').trim().split('');
  const colors = NORM.map((_, i) => a[i * 9 + 4]);
  const mapped = a.map(ch => FACES[colors.indexOf(ch)]);
  const cube = decode(mapped);
  const owner = { id, cube, best: Array(40).fill(0), jobs: [] };
  for (let axis = 0; axis < 3; axis++) for (let inverse = 0; inverse < 2; inverse++) {
    let q = decode(conjugate(mapped, VIEWS[axis]));
    if (inverse) q = inv(q);
    const plain = { owner, cube: q, axis, inverse, depth: h1(tw(q), fl(q), sl(q)), gains: 0, pre: -1 };
    owner.jobs.push(plain);
    for (const pre of PRES) {
      const pq = mul(MP[pre], q);
      owner.jobs.push({ owner, cube: pq, axis, inverse, depth: h1(tw(pq), fl(pq), sl(pq)), gains: 0, pre });
    }
  }
  return owner;
});
const plainJobs = c => c.jobs.filter(j => j.pre < 0);
const preJobs = c => c.jobs.filter(j => j.pre >= 0);
// Stage A: plain jobs establish a first answer per cube.
for (const c of cubes) {
  for (const job of plainJobs(c)) {
    solveView(job, 1000000);
    if (c.best.length < 40) break;
  }
  if (c.best.length === 40) solveView(plainJobs(c)[0], 20000000);
}
// Stage B: premove jobs on cubes that can still improve (best >= 18).
for (const c of cubes) {
  if (c.best.length < 18) continue;
  for (const job of preJobs(c)) solveView(job, 150000);
}
// Stage C: plain jobs again with more budget (catch improvements the
// premoves may have unlocked by lowering best), then the two worst cubes
// get a large allowance on all their jobs.
for (const c of cubes) for (const job of plainJobs(c)) solveView(job, 1500000);
const worst = cubes.slice().sort((a, b) => b.best.length - a.best.length || a.id.localeCompare(b.id)).slice(0, 2);
for (const c of worst) {
  for (const job of plainJobs(c)) solveView(job, 7000000);
  for (const job of preJobs(c)) solveView(job, 200000);
}
fs.mkdirSync(output, { recursive: true, mode: 0o755 });
fs.chmodSync(output, 0o755);
for (const c of cubes) {
  if (c.best.length === 40) throw Error('No solution ' + c.id);
  const dir = output + '/' + c.id;
  fs.mkdirSync(dir, { recursive: true, mode: 0o755 });
  fs.chmodSync(dir, 0o755);
  fs.writeFileSync(dir + '/solution.txt', c.best.map(m => FACES[m / 3 | 0] + ['', '2', "'"][m % 3]).join(' ') + '\n', { mode: 0o644 });
  fs.chmodSync(dir + '/solution.txt', 0o644);
}
if (process.argv.includes('--audit'))
  console.error(JSON.stringify({ lengths: cubes.map(c => c.best.length), total: totalNodes, p1: p1Nodes, p2: p2Nodes, leaves: leafCount, memory: process.memoryUsage(), jobs: cubes.map(c => c.jobs.map(j => [j.depth, j.gains, j.pre])) }));
