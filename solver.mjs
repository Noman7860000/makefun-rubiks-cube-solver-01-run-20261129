// Rubik's Cube solver — an original implementation of Kociemba's two-phase
// algorithm, written from the algorithm's published description.
//
// Method in brief. A cube is kept as cubies (corner permutation/orientation,
// edge permutation/orientation). Phase 1 drives the cube into the subgroup H
// (all corners and edges oriented, the four middle-slice edges in the slice)
// using the coordinates corner-twist (3^7), edge-flip (2^11) and slice-edge
// positions (C(12,4)). Phase 2 finishes the cube inside H using corner
// permutation (8!), U/D-edge permutation (8!) and slice-edge permutation (4!),
// with only the ten moves that preserve H. Both phases are searched with
// IDA* against pruning tables (pattern databases) generated at runtime by
// breadth-first search, so the repository carries no precomputed tables.
// The search is run from several whole-cube orientations and with short
// premoves, keeping the shortest verified solution. Everything is counted in
// nodes, never in wall-clock time, so two runs write identical bytes.
//
// Notation: faces U,R,F,D,L,B are 0..5. A move is face*3+power, power 0 a
// clockwise quarter turn, 1 a half turn, 2 a counter-clockwise quarter turn.
// Corners: 0=URF 1=UFL 2=ULB 3=UBR 4=DFR 5=DLF 6=DBL 7=DRB.
// Edges: 0=UR 1=UF 2=UL 3=UB 4=DR 5=DF 6=DL 7=DB 8=FR 9=FL 10=BL 11=BR.
// The facelet string is Kociemba's: 54 letters, faces U,R,F,D,L,B, nine
// facelets each read row by row as the face is seen from outside.

export const FACES = 'URFDLB';
export const moveName = (m) => FACES[(m / 3) | 0] + ['', '2', "'"][m % 3];
export const moveFace = (m) => (m / 3) | 0;
export const movePower = (m) => m % 3;

// ---------------------------------------------------------------------------
// Small combinatorics helpers (binomials, factorials, Lehmer codes).
// ---------------------------------------------------------------------------

const C = []; // C[n][k], n <= 12
for (let n = 0; n <= 12; n++) {
  C[n] = new Array(13).fill(0);
  C[n][0] = 1;
  C[n][n] = 1;
  for (let k = 1; k < n; k++) C[n][k] = C[n - 1][k - 1] + C[n - 1][k];
}
const FACT = [1, 1, 2, 6, 24, 120, 720, 5040, 40320];

// Lehmer code of a permutation array p (values 0..n-1, each once).
function permToIndex(p) {
  const n = p.length;
  let idx = 0;
  for (let i = 0; i < n; i++) {
    let smaller = 0;
    for (let j = i + 1; j < n; j++) if (p[j] < p[i]) smaller++;
    idx += smaller * FACT[n - 1 - i];
  }
  return idx;
}

// Inverse Lehmer code: index -> permutation array of length n.
function indexToPerm(idx, n, out) {
  const avail = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11];
  for (let i = 0; i < n; i++) {
    const f = FACT[n - 1 - i];
    const q = (idx / f) | 0;
    idx -= q * f;
    out[i] = avail[q];
    avail.splice(q, 1);
  }
  return out;
}

// ---------------------------------------------------------------------------
// The six quarter-turn moves, as cubie permutations and orientation changes.
// A move m acts on a cube c as: newCp[to] = c.cp[m.cp[to]],
// newCo[to] = (c.co[m.cp[to]] + m.co[to]) mod 3 (and likewise for edges).
// These six tables are the definition of what each face turn does.
// ---------------------------------------------------------------------------

const BASIC = [
  // U
  { cp: [3, 0, 1, 2, 4, 5, 6, 7], co: [0, 0, 0, 0, 0, 0, 0, 0],
    ep: [3, 0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11], eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] },
  // R
  { cp: [4, 1, 2, 0, 7, 5, 6, 3], co: [2, 0, 0, 1, 1, 0, 0, 2],
    ep: [8, 1, 2, 3, 11, 5, 6, 7, 4, 9, 10, 0], eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] },
  // F
  { cp: [1, 5, 2, 3, 0, 4, 6, 7], co: [1, 2, 0, 0, 2, 1, 0, 0],
    ep: [0, 9, 2, 3, 4, 8, 6, 7, 1, 5, 10, 11], eo: [0, 1, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0] },
  // D
  { cp: [0, 1, 2, 3, 5, 6, 7, 4], co: [0, 0, 0, 0, 0, 0, 0, 0],
    ep: [0, 1, 2, 3, 5, 6, 7, 4, 8, 9, 10, 11], eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] },
  // L
  { cp: [0, 2, 6, 3, 4, 1, 5, 7], co: [0, 1, 2, 0, 0, 2, 1, 0],
    ep: [0, 1, 10, 3, 4, 5, 9, 7, 8, 2, 6, 11], eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] },
  // B
  { cp: [0, 1, 3, 7, 4, 5, 2, 6], co: [0, 0, 1, 2, 0, 0, 2, 1],
    ep: [0, 1, 2, 11, 4, 5, 6, 10, 8, 9, 3, 7], eo: [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 1] },
];

// Compose two moves: apply a, then b.
function composeMove(a, b) {
  const cp = new Array(8), co = new Array(8), ep = new Array(12), eo = new Array(12);
  for (let to = 0; to < 8; to++) {
    cp[to] = a.cp[b.cp[to]];
    co[to] = (a.co[b.cp[to]] + b.co[to]) % 3;
  }
  for (let to = 0; to < 12; to++) {
    ep[to] = a.ep[b.ep[to]];
    eo[to] = (a.eo[b.ep[to]] + b.eo[to]) % 2;
  }
  return { cp, co, ep, eo };
}

// All 18 moves: move = face*3 + power (0 quarter, 1 half, 2 counter-quarter).
const MOVE18 = new Array(18);
for (let f = 0; f < 6; f++) {
  const q = BASIC[f];
  MOVE18[f * 3] = q;
  MOVE18[f * 3 + 1] = composeMove(q, q);
  MOVE18[f * 3 + 2] = composeMove(MOVE18[f * 3 + 1], q);
}
// Opposite face of each face (U<->D, R<->L, F<->B).
const OPP = [3, 4, 5, 0, 1, 2];

// The ten moves that preserve phase-1 solvedness (subgroup H):
// U, U2, U', D, D2, D', R2, L2, F2, B2.
const P2MOVES = [0, 1, 2, 9, 10, 11, 4, 13, 7, 16];
const P2FACE = P2MOVES.map((m) => (m / 3) | 0);

// ---------------------------------------------------------------------------
// Facelets: the 54-letter string and the cubie form.
// ---------------------------------------------------------------------------

const fl = (face, n) => 9 * FACES.indexOf(face) + n - 1;
const CORNER_FACELET = [
  [fl('U', 9), fl('R', 1), fl('F', 3)], [fl('U', 7), fl('F', 1), fl('L', 3)],
  [fl('U', 1), fl('L', 1), fl('B', 3)], [fl('U', 3), fl('B', 1), fl('R', 3)],
  [fl('D', 3), fl('F', 9), fl('R', 7)], [fl('D', 1), fl('L', 9), fl('F', 7)],
  [fl('D', 7), fl('B', 9), fl('L', 7)], [fl('D', 9), fl('R', 9), fl('B', 7)],
];
const EDGE_FACELET = [
  [fl('U', 6), fl('R', 2)], [fl('U', 8), fl('F', 2)], [fl('U', 4), fl('L', 2)], [fl('U', 2), fl('B', 2)],
  [fl('D', 6), fl('R', 8)], [fl('D', 2), fl('F', 8)], [fl('D', 4), fl('L', 8)], [fl('D', 8), fl('B', 8)],
  [fl('F', 6), fl('R', 4)], [fl('F', 4), fl('L', 6)], [fl('B', 6), fl('L', 4)], [fl('B', 4), fl('R', 6)],
];
const CORNER_COLOR = ['URF', 'UFL', 'ULB', 'UBR', 'DFR', 'DLF', 'DBL', 'DRB'];
const EDGE_COLOR = ['UR', 'UF', 'UL', 'UB', 'DR', 'DF', 'DL', 'DB', 'FR', 'FL', 'BL', 'BR'];

/** A cube in cubie form: { cp, co, ep, eo } (fresh arrays). */
export function solvedCube() {
  return {
    cp: [0, 1, 2, 3, 4, 5, 6, 7], co: [0, 0, 0, 0, 0, 0, 0, 0],
    ep: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11], eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  };
}
export function cloneCube(c) {
  return { cp: c.cp.slice(), co: c.co.slice(), ep: c.ep.slice(), eo: c.eo.slice() };
}
export function isSolved(c) {
  for (let i = 0; i < 8; i++) if (c.cp[i] !== i || c.co[i] !== 0) return false;
  for (let i = 0; i < 12; i++) if (c.ep[i] !== i || c.eo[i] !== 0) return false;
  return true;
}

/** Apply one move (a MOVE18 entry) to a cube, in place. */
export function applyMoveInPlace(c, m) {
  const mv = MOVE18[m];
  const cp = new Array(8), co = new Array(8), ep = new Array(12), eo = new Array(12);
  for (let to = 0; to < 8; to++) {
    cp[to] = c.cp[mv.cp[to]];
    co[to] = (c.co[mv.cp[to]] + mv.co[to]) % 3;
  }
  for (let to = 0; to < 12; to++) {
    ep[to] = c.ep[mv.ep[to]];
    eo[to] = (c.eo[mv.ep[to]] + mv.eo[to]) % 2;
  }
  c.cp = cp; c.co = co; c.ep = ep; c.eo = eo;
  return c;
}

/** Apply a list of move numbers to a cube, in place. */
export function applyMovesInPlace(c, moves) {
  for (let i = 0; i < moves.length; i++) applyMoveInPlace(c, moves[i]);
  return c;
}

/** The facelet string of a cube. */
export function toFacelets(c) {
  const out = new Array(54);
  for (let i = 0; i < 6; i++) out[9 * i + 4] = FACES[i];
  for (let i = 0; i < 8; i++) {
    for (let n = 0; n < 3; n++) out[CORNER_FACELET[i][(n + c.co[i]) % 3]] = CORNER_COLOR[c.cp[i]][n];
  }
  for (let i = 0; i < 12; i++) {
    for (let n = 0; n < 2; n++) out[EDGE_FACELET[i][(n + c.eo[i]) % 2]] = EDGE_COLOR[c.ep[i]][n];
  }
  return out.join('');
}

/** The cube a facelet string names, or null when it names no reachable cube. */
export function fromFacelets(s) {
  if (typeof s !== 'string' || !/^[URFDLB]{54}$/.test(s)) return null;
  for (let i = 0; i < 6; i++) if (s[9 * i + 4] !== FACES[i]) return null;
  const c = solvedCube();
  const seenC = new Set();
  for (let i = 0; i < 8; i++) {
    let ori = 0;
    while (ori < 3 && s[CORNER_FACELET[i][ori]] !== 'U' && s[CORNER_FACELET[i][ori]] !== 'D') ori++;
    if (ori === 3) return null;
    const col1 = s[CORNER_FACELET[i][(ori + 1) % 3]];
    const col2 = s[CORNER_FACELET[i][(ori + 2) % 3]];
    const j = CORNER_COLOR.findIndex((cc) => cc[0] === s[CORNER_FACELET[i][ori]] && cc[1] === col1 && cc[2] === col2);
    if (j < 0 || seenC.has(j)) return null;
    seenC.add(j);
    c.cp[i] = j;
    c.co[i] = ori;
  }
  const seenE = new Set();
  for (let i = 0; i < 12; i++) {
    const a = s[EDGE_FACELET[i][0]];
    const b = s[EDGE_FACELET[i][1]];
    let j = EDGE_COLOR.findIndex((ec) => ec[0] === a && ec[1] === b);
    let o = 0;
    if (j < 0) {
      j = EDGE_COLOR.findIndex((ec) => ec[0] === b && ec[1] === a);
      o = 1;
    }
    if (j < 0 || seenE.has(j)) return null;
    seenE.add(j);
    c.ep[i] = j;
    c.eo[i] = o;
  }
  if (toFacelets(c) !== s) return null;
  return c;
}

// ---------------------------------------------------------------------------
// Coordinates.
// ---------------------------------------------------------------------------

// Corner twist: co[0..6] as a base-3 number (co[7] is forced). Solved = 0.
export function twistOf(co) {
  let t = 0;
  for (let i = 0; i < 7; i++) t = t * 3 + co[i];
  return t;
}
export function twistToCo(t, co) {
  let sum = 0;
  for (let i = 6; i >= 0; i--) {
    co[i] = t % 3;
    sum += co[i];
    t = (t / 3) | 0;
  }
  co[7] = (3 - (sum % 3)) % 3;
  return co;
}

// Edge flip: eo[0..10] as a base-2 number (eo[11] is forced). Solved = 0.
export function flipOf(eo) {
  let f = 0;
  for (let i = 0; i < 11; i++) f = f * 2 + eo[i];
  return f;
}
export function flipToEo(f, eo) {
  let sum = 0;
  for (let i = 10; i >= 0; i--) {
    eo[i] = f % 2;
    sum += eo[i];
    f = (f / 2) | 0;
  }
  eo[11] = (2 - (sum % 2)) % 2;
  return eo;
}

// Slice positions: the four positions holding slice edges (ep values 8..11),
// ranked colex (C(p0,1)+C(p1,2)+C(p2,3)+C(p3,4)), then flipped so the solved
// positions {8,9,10,11} rank 0. Range 0..494.
export function sliceOf(ep) {
  let idx = 0;
  let k = 1;
  for (let i = 0; i < 12; i++) {
    if (ep[i] >= 8) {
      idx += C[i][k];
      k++;
    }
  }
  return 494 - idx;
}
export function sliceToPositions(s, pos) {
  let colex = 494 - s;
  let p = 11;
  for (let k = 4; k >= 1; k--) {
    while (C[p][k] > colex) p--;
    pos[k - 1] = p;
    colex -= C[p][k];
    p--;
  }
  return pos; // increasing positions of the four slice edges
}

// Corner permutation (Lehmer, 0..40319). Solved = 0.
export const cpermOf = (cp) => permToIndex(cp);
// U/D-edge permutation: the eight edges 0..7 in slots 0..7 (Lehmer, 0..40319).
export function epermUDOf(ep) {
  const ud = new Array(8);
  for (let i = 0; i < 8; i++) ud[i] = ep[i];
  return permToIndex(ud);
}
// Slice-edge permutation: the four edges 8..11 in slots 8..11 (Lehmer, 0..23).
export function slicePermOf(ep) {
  const sl = new Array(4);
  for (let i = 0; i < 4; i++) sl[i] = ep[8 + i] - 8;
  return permToIndex(sl);
}

// ---------------------------------------------------------------------------
// Move tables for the coordinates, and pruning tables (BFS from solved).
// All generated at runtime on first use; nothing precomputed is shipped.
// ---------------------------------------------------------------------------

let TWIST_MOVE, FLIP_MOVE, SLICE_MOVE; // [coord * 18 + move]
let CPERM_MOVE, EPERM_MOVE, SLICEPERM_MOVE; // [coord * 10 + phase-2 move index]
let SLICE_TWIST_PRUN, SLICE_FLIP_PRUN, TWIST_FLIP_PRUN; // phase 1 pair tables
let CPERM_SLICE_PRUN, EPERM_SLICE_PRUN; // phase 2: [perm * 24 + slicePerm]
let TABLES_READY = false;

export function tablesReady() { return TABLES_READY; }

function buildMoveTables() {
  // Twist: 2187 x 18.
  TWIST_MOVE = new Uint16Array(2187 * 18);
  {
    const co = new Array(8), nc = new Array(8);
    for (let t = 0; t < 2187; t++) {
      twistToCo(t, co);
      for (let m = 0; m < 18; m++) {
        const mv = MOVE18[m];
        for (let i = 0; i < 8; i++) nc[i] = (co[mv.cp[i]] + mv.co[i]) % 3;
        TWIST_MOVE[t * 18 + m] = twistOf(nc);
      }
    }
  }
  // Flip: 2048 x 18.
  FLIP_MOVE = new Uint16Array(2048 * 18);
  {
    const eo = new Array(12), ne = new Array(12);
    for (let f = 0; f < 2048; f++) {
      flipToEo(f, eo);
      for (let m = 0; m < 18; m++) {
        const mv = MOVE18[m];
        for (let i = 0; i < 12; i++) ne[i] = (eo[mv.ep[i]] + mv.eo[i]) % 2;
        FLIP_MOVE[f * 18 + m] = flipOf(ne);
      }
    }
  }
  // Slice positions: 495 x 18. A move permutes positions: a slice edge lands
  // on slot `to` exactly when slot mv.ep[to] held one before.
  SLICE_MOVE = new Uint16Array(495 * 18);
  {
    const pos = new Array(4), held = new Array(12), nheld = new Array(12);
    for (let s = 0; s < 495; s++) {
      sliceToPositions(s, pos);
      held.fill(false);
      for (let i = 0; i < 4; i++) held[pos[i]] = true;
      for (let m = 0; m < 18; m++) {
        const mv = MOVE18[m];
        for (let to = 0; to < 12; to++) nheld[to] = held[mv.ep[to]];
        SLICE_MOVE[s * 18 + m] = sliceOf(nheld.map((h) => (h ? 8 : 0)));
      }
    }
  }
  // Phase-2 move tables: corner perm, U/D-edge perm, slice-edge perm, each
  // over the ten phase-2 moves. The permutation a phase-2 move induces on
  // the U/D slots (0..7) and on the slice slots (8..11) is read off its
  // edge table; phase-2 moves keep the two slot sets separate.
  const udPerm = [], slPerm = [];
  for (let k = 0; k < 10; k++) {
    const mv = MOVE18[P2MOVES[k]];
    const up = new Array(8), sp = new Array(4);
    for (let i = 0; i < 8; i++) up[i] = mv.ep[i];
    for (let i = 0; i < 4; i++) sp[i] = mv.ep[8 + i] - 8;
    udPerm.push(up);
    slPerm.push(sp);
  }
  CPERM_MOVE = new Uint16Array(40320 * 10);
  {
    const cp = new Array(8), nc = new Array(8);
    for (let c = 0; c < 40320; c++) {
      indexToPerm(c, 8, cp);
      for (let k = 0; k < 10; k++) {
        const mv = MOVE18[P2MOVES[k]];
        for (let i = 0; i < 8; i++) nc[i] = cp[mv.cp[i]];
        CPERM_MOVE[c * 10 + k] = permToIndex(nc);
      }
    }
  }
  EPERM_MOVE = new Uint16Array(40320 * 10);
  {
    const ud = new Array(8), nu = new Array(8);
    for (let e = 0; e < 40320; e++) {
      indexToPerm(e, 8, ud);
      for (let k = 0; k < 10; k++) {
        const up = udPerm[k];
        for (let i = 0; i < 8; i++) nu[i] = ud[up[i]];
        EPERM_MOVE[e * 10 + k] = permToIndex(nu);
      }
    }
  }
  SLICEPERM_MOVE = new Uint16Array(24 * 10);
  {
    const sl = new Array(4), ns = new Array(4);
    for (let s = 0; s < 24; s++) {
      indexToPerm(s, 4, sl);
      for (let k = 0; k < 10; k++) {
        const sp = slPerm[k];
        for (let i = 0; i < 4; i++) ns[i] = sl[sp[i]];
        SLICEPERM_MOVE[s * 10 + k] = permToIndex(ns);
      }
    }
  }
}

// Breadth-first distances from the solved state over a pair of coordinates:
// state = a * n2 + b, move m sends it to move1[a*nMoves+m] * n2 + move2[b*nMoves+m].
function bfsPair(n1, n2, nMoves, move1, move2) {
  const N = n1 * n2;
  const prun = new Int8Array(N).fill(-1);
  const queue = new Int32Array(N);
  prun[0] = 0;
  queue[0] = 0;
  let head = 0, tail = 1;
  while (head < tail) {
    const levelEnd = tail;
    const depth = prun[queue[head]] + 1;
    while (head < levelEnd) {
      const s = queue[head++];
      const a = (s / n2) | 0;
      const b = s - a * n2;
      const ba = a * nMoves, bb = b * nMoves;
      for (let m = 0; m < nMoves; m++) {
        const ns = move1[ba + m] * n2 + move2[bb + m];
        if (prun[ns] < 0) {
          prun[ns] = depth;
          queue[tail++] = ns;
        }
      }
    }
  }
  return prun;
}

export function initTables() {
  if (TABLES_READY) return;
  buildMoveTables();
  SLICE_TWIST_PRUN = bfsPair(495, 2187, 18, SLICE_MOVE, TWIST_MOVE);
  SLICE_FLIP_PRUN = bfsPair(495, 2048, 18, SLICE_MOVE, FLIP_MOVE);
  TWIST_FLIP_PRUN = bfsPair(2187, 2048, 18, TWIST_MOVE, FLIP_MOVE);
  CPERM_SLICE_PRUN = bfsPair(40320, 24, 10, CPERM_MOVE, SLICEPERM_MOVE);
  EPERM_SLICE_PRUN = bfsPair(40320, 24, 10, EPERM_MOVE, SLICEPERM_MOVE);
  TABLES_READY = true;
}

// Max depth recorded in a pruning table (for diagnostics).
export function prunMaxDepth(prun) {
  let mx = 0;
  for (let i = 0; i < prun.length; i++) if (prun[i] > mx) mx = prun[i];
  return mx;
}
export function prunUnfilled(prun) {
  let n = 0;
  for (let i = 0; i < prun.length; i++) if (prun[i] < 0) n++;
  return n;
}
export function getPrunTables() {
  return { SLICE_TWIST_PRUN, SLICE_FLIP_PRUN, TWIST_FLIP_PRUN, CPERM_SLICE_PRUN, EPERM_SLICE_PRUN };
}
export function getMoveTables() {
  return { TWIST_MOVE, FLIP_MOVE, SLICE_MOVE, CPERM_MOVE, EPERM_MOVE, SLICEPERM_MOVE };
}

// ---------------------------------------------------------------------------
// Search. All budgets are node counts, never wall-clock time, so the search
// is fully deterministic.
// ---------------------------------------------------------------------------

// Per-attempt search state (module level so the recursive searches stay lean).
let nodeCount = 0;
let nodeBudget = 0;
let attemptAbort = false; // node budget spent: unwind the whole attempt
let p2CallStart = 0;
let p2NodeCap = 0;
let p2Abort = false; // this phase-2 call spent its node allowance
let attemptCube = null; // the cube this attempt is solving
let bestLen = 99;
let bestSeq = null;
let solutionsTried = 0; // phase-2 searches started at this phase-1 depth
let solutionCap = 0; // max phase-2 searches per phase-1 depth
let levelDone = false; // solution cap hit: stop enumerating this depth
let attemptStats = []; // per phase-1 depth: { maxD, nodes, bestLen, solutionsTried }
let p2Calls = 0;
let p2NodesTotal = 0;
let solutionHook = null; // diagnostic only: called with (depth, h2) per phase-1 solution
export function setSolutionHook(fn) { solutionHook = fn; }
export function getAttemptStats() { return attemptStats; }
export function getP2Stats() { return { p2Calls, p2NodesTotal }; }

export function lastNodeCount() { return nodeCount; }

// Phase-1 lower bound: the max of the three pair-pattern distances. Each
// pair table is the exact distance in that pair of coordinates, so the max
// is a valid lower bound on the moves still needed to finish phase 1.
function phase1Bound(twist, flip, slice) {
  const a = SLICE_TWIST_PRUN[slice * 2187 + twist];
  const b = SLICE_FLIP_PRUN[slice * 2048 + flip];
  const c = TWIST_FLIP_PRUN[twist * 2048 + flip];
  return a > b ? (a > c ? a : c) : (b > c ? b : c);
}
// moves solving it, up to `limit` moves. First found at each depth is
// optimal for that depth, so the first success overall is optimal.
function dfs2(cp, ep, sl, depth, maxD, lastFace, seq) {
  nodeCount++;
  if (nodeCount > nodeBudget) { attemptAbort = true; return false; }
  if (nodeCount - p2CallStart > p2NodeCap) { p2Abort = true; return false; }
  const h = Math.max(CPERM_SLICE_PRUN[cp * 24 + sl], EPERM_SLICE_PRUN[ep * 24 + sl]);
  if (h === 0) return true;
  if (depth + h > maxD) return false;
  const cb = cp * 10, eb = ep * 10, sb = sl * 10;
  for (let k = 0; k < 10; k++) {
    const f = P2FACE[k];
    if (f === lastFace) continue;
    if (f === OPP[lastFace] && f < lastFace) continue; // U/D, R/L, F/B commute: one order only
    seq.push(P2MOVES[k]);
    if (dfs2(CPERM_MOVE[cb + k], EPERM_MOVE[eb + k], SLICEPERM_MOVE[sb + k], depth + 1, maxD, f, seq)) return true;
    seq.pop();
    if (attemptAbort || p2Abort) return false;
  }
  return false;
}

function phase2(cp, ep, sl, limit) {
  const startH = Math.max(CPERM_SLICE_PRUN[cp * 24 + sl], EPERM_SLICE_PRUN[ep * 24 + sl]);
  const cap = limit > 18 ? 18 : limit; // phase 2 never needs more than 18
  p2CallStart = nodeCount;
  p2Abort = false;
  for (let maxD = startH; maxD <= cap; maxD++) {
    const seq = [];
    if (dfs2(cp, ep, sl, 0, maxD, -1, seq)) return seq;
    if (attemptAbort || p2Abort) return null;
  }
  return null;
}

// Called when phase 1 reaches a solved (twist, flip, slice) state at `depth`.
// Replays the phase-1 moves on the attempt cube to get the phase-2 state,
// then runs phase 2 when it can still improve the best total found.
function onPhase1Solution(seq1, depth) {
  if (solutionsTried >= solutionCap) { levelDone = true; return; }
  const cube = cloneCube(attemptCube);
  applyMovesInPlace(cube, seq1);
  const cp = cpermOf(cube.cp);
  const ep = epermUDOf(cube.ep);
  const sl = slicePermOf(cube.ep);
  const h2 = Math.max(CPERM_SLICE_PRUN[cp * 24 + sl], EPERM_SLICE_PRUN[ep * 24 + sl]);
  if (solutionHook !== null) solutionHook(depth, h2);
  if (depth + h2 >= bestLen) return;
  solutionsTried++;
  const before = nodeCount;
  const seq2 = phase2(cp, ep, sl, bestLen - 1 - depth);
  p2Calls++;
  p2NodesTotal += nodeCount - before;
  if (seq2 !== null) {
    const total = depth + seq2.length;
    if (total < bestLen) {
      bestLen = total;
      bestSeq = seq1.slice().concat(seq2);
    }
  }
}

// Phase-1 IDA* to `maxD` moves. Phase-1 solutions are handled only when they
// sit at exactly `maxD` moves: shallower ones were handled when the search
// ran with that smaller limit, so nothing is processed twice. Searching
// shallow depths first matters under a node budget: the best totals come
// from the shallowest phase-1 depths, so those are enumerated completely
// before deeper (and far larger) trees are touched.
function dfs1(twist, flip, slice, depth, maxD, lastFace, seq) {
  nodeCount++;
  if (nodeCount > nodeBudget) { attemptAbort = true; return; }
  const h = phase1Bound(twist, flip, slice);
  if (h === 0) {
    if (depth === maxD) onPhase1Solution(seq, depth);
    return;
  }
  if (depth + h > maxD) return;
  if (depth + h >= bestLen) return; // even a zero-move phase 2 could not improve the best total
  const tb = twist * 18, fb = flip * 18, sb = slice * 18;
  for (let m = 0; m < 18; m++) {
    const f = (m / 3) | 0;
    if (f === lastFace) continue;
    if (f === OPP[lastFace] && f < lastFace) continue; // opposite faces commute: one order only
    seq.push(m);
    dfs1(TWIST_MOVE[tb + m], FLIP_MOVE[fb + m], SLICE_MOVE[sb + m], depth + 1, maxD, f, seq);
    seq.pop();
    if (attemptAbort || levelDone) return;
  }
}

// One two-phase attempt on a cube: iterative-deepening phase 1 (depth 0..12),
// phase 2 for each phase-1 solution that can still improve the best total.
// Returns the shortest move list found (or null when the node budget ran out
// before any solution was found).
function solveAttempt(cube, budget, solCap, p2Cap) {
  nodeCount = 0;
  nodeBudget = budget;
  attemptAbort = false;
  attemptCube = cube;
  bestLen = 99;
  bestSeq = null;
  solutionCap = solCap;
  p2NodeCap = p2Cap;
  attemptStats = [];
  p2Calls = 0;
  p2NodesTotal = 0;
  const t0 = twistOf(cube.co);
  const f0 = flipOf(cube.eo);
  const s0 = sliceOf(cube.ep);
  for (let maxD = 0; maxD <= 12 && maxD < bestLen; maxD++) {
    if (attemptAbort) break;
    solutionsTried = 0;
    levelDone = false;
    dfs1(t0, f0, s0, 0, maxD, -1, []);
    attemptStats.push({ maxD, nodes: nodeCount, bestLen, solutionsTried });
  }
  return bestSeq;
}

// ---------------------------------------------------------------------------
// Whole-cube orientations (all 24 rotations), premoves, and the driver.
// ---------------------------------------------------------------------------

// 3D coordinates of a facelet (face, row, col), row/col as seen from outside
// with U up (F at the bottom of U's picture, F at the top of D's).
function faceletPos(face, r, c) {
  switch (face) {
    case 0: return [c - 1, 1, r - 1]; // U
    case 1: return [1, 1 - r, 1 - c]; // R
    case 2: return [c - 1, 1 - r, 1]; // F
    case 3: return [c - 1, -1, 1 - r]; // D
    case 4: return [-1, 1 - r, c - 1]; // L
    default: return [1 - c, 1 - r, -1]; // B
  }
}
const FACE_DIR = [[0, 1, 0], [1, 0, 0], [0, 0, 1], [0, -1, 0], [-1, 0, 0], [0, 0, -1]];
const rotX = (v) => [v[0], -v[2], v[1]];
const rotY = (v) => [v[2], v[1], -v[0]];

// Build the 24 rotations by closing {rotX, rotY} under composition. Each
// rotation carries sigma (which face each face goes to) and pi (which
// facelet index each facelet moves to), so a cube can be re-expressed in
// that orientation and a solution mapped back.
function buildRotations() {
  const keyOf = (R) => R.map((v) => v.join(',')).join(';');
  // A rotation is stored as the images of the three basis vectors e_x, e_y, e_z.
  const applyRot = (R, v) => [
    R[0][0] * v[0] + R[1][0] * v[1] + R[2][0] * v[2],
    R[0][1] * v[0] + R[1][1] * v[1] + R[2][1] * v[2],
    R[0][2] * v[0] + R[1][2] * v[1] + R[2][2] * v[2],
  ];
  // A after B: (A o B)(e_j) = A(B(e_j)).
  const compose = (A, B) => B.map((v) => applyRot(A, v));
  const matOf = (fn) => [fn([1, 0, 0]), fn([0, 1, 0]), fn([0, 0, 1])];
  const id = matOf((v) => v);
  const gx = matOf(rotX), gy = matOf(rotY);
  const seen = new Map();
  const queue = [id];
  seen.set(keyOf(id), id);
  while (queue.length > 0) {
    const R = queue.shift();
    for (const G of [gx, gy]) {
      const N = compose(G, R);
      const k = keyOf(N);
      if (!seen.has(k)) {
        seen.set(k, N);
        queue.push(N);
      }
    }
  }
  // Facelet lookup: (position, normal) -> facelet index.
  const byPosNormal = new Map();
  for (let face = 0; face < 6; face++) {
    for (let r = 0; r < 3; r++) {
      for (let c = 0; c < 3; c++) {
        const p = faceletPos(face, r, c);
        byPosNormal.set(p.join(',') + '|' + FACE_DIR[face].join(','), face * 9 + r * 3 + c);
      }
    }
  }
  const dirIndex = (v) => {
    for (let f = 0; f < 6; f++) {
      if (FACE_DIR[f][0] === v[0] && FACE_DIR[f][1] === v[1] && FACE_DIR[f][2] === v[2]) return f;
    }
    return -1;
  };
  const rotations = [];
  for (const R of seen.values()) {
    const sigma = new Array(6);
    for (let f = 0; f < 6; f++) sigma[f] = dirIndex(applyRot(R, FACE_DIR[f]));
    const invSigma = new Array(6);
    for (let f = 0; f < 6; f++) invSigma[sigma[f]] = f;
    const pi = new Array(54);
    for (let face = 0; face < 6; face++) {
      for (let r = 0; r < 3; r++) {
        for (let c = 0; c < 3; c++) {
          const i = face * 9 + r * 3 + c;
          const np = applyRot(R, faceletPos(face, r, c));
          const nn = applyRot(R, FACE_DIR[face]);
          pi[i] = byPosNormal.get(np.join(',') + '|' + nn.join(','));
        }
      }
    }
    rotations.push({ sigma, invSigma, pi });
  }
  // Order the orientations round-robin over the three U/D axes (the pair of
  // opposite faces on U and D), so that whichever axis suits a cube best is
  // sampled early: for a given cube one axis is clearly best, and all eight
  // orientations of that axis give near-identical results, so spreading the
  // axes out finds the good ones sooner. Identity stays first.
  const axisOf = (rot) => Math.min(rot.invSigma[0], OPP[rot.invSigma[0]]);
  const groups = [[], [], []];
  for (const rot of rotations) groups[axisOf(rot)].push(rot);
  const ordered = [];
  for (let r = 0; r < 8; r++) {
    for (let g = 0; g < 3; g++) {
      if (r < groups[g].length) ordered.push(groups[g][r]);
    }
  }
  // Identity is groups[0][0] (axis UD, first in its group); make sure it leads.
  const idIdx = ordered.findIndex((rot) => rot.invSigma.every((v, i) => v === i));
  if (idIdx > 0) {
    const [idRot] = ordered.splice(idIdx, 1);
    ordered.unshift(idRot);
  }
  return ordered;
}
const ROTATIONS = buildRotations();

// The cube re-expressed in orientation `rot`: facelet i moves to pi[i],
// and every colour is relabelled by sigma, which puts each centre back on
// its own face (a bare rotation would leave the centres permuted, which no
// reachable cube has). The result is the cube the sigma-relabeled scramble
// would produce, so a solution for it maps back by invSigma.
function rotateCube(cube, rot) {
  const s = toFacelets(cube);
  const out = new Array(54);
  for (let i = 0; i < 54; i++) out[rot.pi[i]] = FACES[rot.sigma[FACES.indexOf(s[i])]];
  return fromFacelets(out.join(''));
}

// A move list for the oriented cube, mapped back to the original cube: a
// turn of face f on the oriented cube is a turn of face invSigma[f] here.
function mapMovesBack(moves, rot) {
  const out = new Array(moves.length);
  for (let i = 0; i < moves.length; i++) {
    out[i] = rot.invSigma[(moves[i] / 3) | 0] * 3 + (moves[i] % 3);
  }
  return out;
}

// Merge adjacent turns of the same face (U U -> U2, U U' -> cancel, ...).
// A stack pass handles chains (U U' U -> U).
export function simplifyMoves(moves) {
  const out = [];
  for (let i = 0; i < moves.length; i++) {
    const m = moves[i];
    const top = out.length > 0 ? out[out.length - 1] : -1;
    if (top >= 0 && ((top / 3) | 0) === ((m / 3) | 0)) {
      const q = (top % 3 + m % 3 + 2) % 4; // total quarter turns mod 4
      out.pop();
      if (q === 1) out.push(((m / 3) | 0) * 3);
      else if (q === 2) out.push(((m / 3) | 0) * 3 + 1);
      else if (q === 3) out.push(((m / 3) | 0) * 3 + 2);
    } else {
      out.push(m);
    }
  }
  return out;
}

// Fixed attempt budgets (node counts). Tuned on the practice set: 3M nodes
// per orientation reaches the two-phase optimum for these cubes (2M does
// not; 4M+ finds nothing more), and ten cubes finish in ~37s including
// table generation, well inside the 60-second wall budget on one CPU.
const BUDGET = {
  identity: { nodes: 3000000, solCap: 200, p2Cap: 100000 },
  orient: { nodes: 3000000, solCap: 200, p2Cap: 100000 },
  fallback: { nodes: 20000000, solCap: 1, p2Cap: 5000000 },
  cubeNodes: 72000000, // stop starting new attempts past this per cube
  stopAt: 16, // stop looking for shorter once a solution this short is found
};

export function rotationsCount() { return ROTATIONS.length; }
export function getRotations() { return ROTATIONS; }
export { rotateCube, mapMovesBack };
export function configureBudgets(partial) { Object.assign(BUDGET, partial); }
export { solveAttempt };

/** Solve one cube (facelet string). Returns the move string, or '' if no
 *  verified solution could be found (never expected: the fallback attempt
 *  searches until it finds one). Every returned solution is replayed on
 *  the cube before it is accepted. */
export function solveCube(facelets) {
  initTables();
  const base = fromFacelets(facelets);
  if (base === null) return '';
  let best = null; // move list
  let spent = 0;
  const consider = (moves) => {
    if (moves === null) return;
    if (best === null || moves.length < best.length) best = moves;
  };
  const attempt = (cube, budget) => {
    const seq = solveAttempt(cube, budget.nodes, budget.solCap, budget.p2Cap);
    spent += lastNodeCount();
    return seq;
  };

  // 1. The cube as given.
  consider(attempt(base, BUDGET.identity));

  // 2. Every other whole-cube orientation, while the best is still long.
  if (best === null || best.length > BUDGET.stopAt) {
    for (let i = 1; i < ROTATIONS.length; i++) {
      if (best !== null && best.length <= BUDGET.stopAt) break;
      if (spent >= BUDGET.cubeNodes) break;
      const oriented = rotateCube(base, ROTATIONS[i]);
      const seq = attempt(oriented, BUDGET.orient);
      if (seq !== null) consider(mapMovesBack(seq, ROTATIONS[i]));
    }
  }

  // 3. Last resort: one exhaustive attempt (first solution only).
  if (best === null) {
    const seq = attempt(base, BUDGET.fallback);
    if (seq !== null) consider(seq);
  }

  if (best === null) return '';
  // Safety: replay the chosen solution on the cube; never emit a wrong one.
  const check = cloneCube(base);
  applyMovesInPlace(check, best);
  if (!isSolved(check)) return '';
  return best.map(moveName).join(' ');
}
