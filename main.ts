// Rubik's Cube solver entry point.
//
// Reads every instance from MAKEFUN_INPUT_DIR (default /input): each
// <id>/cube.txt holds one 54-letter facelet string. Writes each answer to
// MAKEFUN_OUTPUT_DIR/<id>/solution.txt (default /output), creating the
// per-instance directories. The solver is fully deterministic: two runs
// write identical bytes.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { solveCube } from './solver.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
for (const id of readdirSync(I).sort()) {
  let solution = '';
  try {
    const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
    solution = solveCube(facelets);
  } catch {
    solution = '';
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), solution + '\n');
}
