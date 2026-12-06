import { existsSync, renameSync, writeFileSync } from 'node:fs';
import { parseArgs } from 'node:util';

const { values } = parseArgs({ options: {
  prime: { type: 'string', default: '719' },
  supports: { type: 'string' },
  seed: { type: 'string', default: '719' },
  seconds: { type: 'string', default: '1200' },
  moves: { type: 'string', default: String(Number.MAX_SAFE_INTEGER) },
  'stop-file': { type: 'string' },
  output: { type: 'string' },
} });

const prime = Number(values.prime);
const sizes = (values.supports ?? '').split(',').map(Number);
const seed = Number(values.seed);
const seconds = Number(values.seconds);
const moveLimit = Number(values.moves);
const output = values.output;
const width = (prime - 1) / 2;
if (!Number.isSafeInteger(prime) || prime < 3 || prime % 2 === 0 ||
    !Number.isSafeInteger(seed) || seed <= 0 || seed > 0xffffffff ||
    !Number.isSafeInteger(moveLimit) || moveLimit < 0 || !Number.isFinite(seconds) || seconds <= 0 ||
    sizes.length !== 4 || sizes.some(size => !Number.isInteger(size) || size < 0 || size > width) || !output) {
  throw new Error('Choose an odd prime, four comma-separated support sizes, and an output path.');
}
for (let divisor = 3; divisor * divisor <= prime; divisor += 2) {
  if (prime % divisor === 0) throw new Error('The group order must be prime.');
}
const sum = sizes.reduce((total, size) => total + size, 0);
const overlap = sizes.reduce((total, size) => total + size * (size - 1), 0) / (prime - 1);
const correlation = 4 * (prime - sum + overlap);
if (!Number.isInteger(overlap) || correlation % 512 !== 0) {
  throw new Error('These sizes cannot have the proposed constant autocorrelation.');
}

let state = seed;
function random() {
  state ^= state << 13;
  state ^= state >>> 17;
  state ^= state << 5;
  return (state >>> 0) / 0x100000000;
}

const distances = Int32Array.from({ length: prime }, (_, difference) => Math.min(difference, prime - difference));

const rows = sizes.map(size => new Int32Array(size));
const occupied = sizes.map(() => new Uint8Array(prime));
const movable = [];
const firstPair = sizes.findIndex(size => size >= 2);
for (let i = 0; i < rows.length; i++) {
  for (let j = i === firstPair ? 2 : 1; j < sizes[i]; j++) movable.push([i, j]);
}

function initialize(previous) {
  for (let i = 0; i < rows.length; i++) {
    occupied[i].fill(0);
    for (let j = 0; j < rows[i].length; j++) {
      let site;
      if (previous) site = previous[i][j];
      else if (j === 0 || (j === 1 && i === firstPair)) site = j;
      else {
        do site = Math.floor(random() * prime); while (occupied[i][site]);
      }
      rows[i][j] = site;
      occupied[i][site] = 1;
    }
  }
}

function recount() {
  const counts = new Int32Array(width + 1);
  for (const sites of rows) {
    for (let i = 0; i < sites.length; i++) {
      for (let j = i + 1; j < sites.length; j++) counts[distances[Math.abs(sites[i] - sites[j])]]++;
    }
  }
  const score = counts.subarray(1).reduce((total, count) => total + (count - overlap)**2, 0);
  return { counts, score };
}

const start = Date.now();
let moves = 0;
let best = Infinity;
let bestRows;
let restart = 0;
const cycle = 500_000;
const stop = () => Date.now() - start >= seconds * 1000 ||
  (values['stop-file'] !== undefined && existsSync(values['stop-file']));

function save(score, counts) {
  best = score;
  bestRows = rows.map(sites => sites.slice());
  const record = { order: 4 * prime, prime, support_sizes: sizes, overlap, correlation, seed, moves,
    score, unequal_shift_pairs: counts.subarray(1).filter(value => value !== overlap).length,
    supports: bestRows.map(sites => Array.from(sites).sort((a, b) => a - b)),
    status: score === 0 ? 'PROVED' : 'UNKNOWN' };
  writeFileSync(`${output}.tmp`, `${JSON.stringify(record, null, 2)}\n`);
  renameSync(`${output}.tmp`, output);
}

while (moves <= moveLimit && !stop()) {
  initialize(restart % 4 === 0 ? null : bestRows);
  let { counts, score } = recount();
  if (score < best) save(score, counts);
  if (score === 0 || moves === moveLimit || movable.length === 0) break;

  let temperature = 7;
  for (let step = 0; step < cycle && moves < moveLimit; step++) {
    if (step % 8192 === 0) {
      if (stop()) break;
      const verified = recount();
      if (verified.score !== score || verified.counts.some((count, i) => count !== counts[i])) {
        throw new Error('Incremental difference counts do not agree with a recount.');
      }
      temperature = 7 * Math.exp(-3.7 * step / cycle);
    }
    const [word, position] = movable[Math.floor(random() * movable.length)];
    const sites = rows[word];
    const old = sites[position];
    let replacement;
    do replacement = Math.floor(random() * prime); while (occupied[word][replacement]);

    let change = 0;
    for (let j = 0; j < sites.length; j++) {
      if (j === position) continue;
      const distance = distances[Math.abs(old - sites[j])];
      change += 1 - 2 * (counts[distance]-- - overlap);
    }
    for (let j = 0; j < sites.length; j++) {
      if (j === position) continue;
      const distance = distances[Math.abs(replacement - sites[j])];
      change += 1 + 2 * (counts[distance]++ - overlap);
    }
    moves++;
    if (change <= 0 || random() < Math.exp(-change / temperature)) {
      occupied[word][old] = 0;
      occupied[word][replacement] = 1;
      sites[position] = replacement;
      score += change;
      if (score < best) save(score, counts);
      if (score === 0) break;
    } else {
      for (let j = 0; j < sites.length; j++) {
        if (j === position) continue;
        counts[distances[Math.abs(old - sites[j])]]++;
        counts[distances[Math.abs(replacement - sites[j])]]--;
      }
    }
  }
  if (best === 0 || moves === moveLimit) break;
  restart++;
}

console.log(JSON.stringify({ order: 4 * prime, sizes, best_score: best, moves, restarts: restart }));
