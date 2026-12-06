import { existsSync, readFileSync, renameSync, writeFileSync } from 'node:fs';
import { parseArgs } from 'node:util';

const { values } = parseArgs({ options: {
  prime: { type: 'string', default: '751' },
  index: { type: 'string', default: '25' },
  profile: { type: 'string' },
  seconds: { type: 'string', default: '1800' },
  'stop-file': { type: 'string' },
  output: { type: 'string' },
} });

const prime = Number(values.prime);
const index = Number(values.index);
const profile = (values.profile ?? '').split(',').map(Number).sort((a, b) => a - b);
const seconds = Number(values.seconds);
const orbit = (prime - 1) / index;
if (!Number.isInteger(prime) || prime < 3 || prime > 65535 || prime % 4 !== 3 ||
    !Number.isInteger(index) || index < 1 || index > 25 || !Number.isInteger(orbit) || orbit % 2 !== 0 ||
    profile.length !== 4 || profile.some(level => !Number.isInteger(level) || level < 0 || level > index) ||
    !Number.isFinite(seconds) || seconds <= 0 || !values.output) {
  throw new Error('Supply an odd prime congruent to 3 modulo 4, a symmetric index up to 25, four counts, and an output.');
}

const full = (1 << index) - 1;
const failure = 1 << index;
const rotate = (mask, shift) => ((mask << shift) & full) | (mask >>> (index - shift));
const bitIndex = bit => 31 - Math.clz32(bit);
function weight(mask) {
  mask -= (mask >>> 1) & 0x55555555;
  mask = (mask & 0x33333333) + ((mask >>> 2) & 0x33333333);
  return Math.imul((mask + (mask >>> 4)) & 0x0f0f0f0f, 0x01010101) >>> 24;
}

function labelsForPrime() {
  const labels = new Int8Array(prime);
  for (let generator = 2; generator < prime; generator++) {
    let order = 0;
    let x = 1;
    do {
      labels[x] = order % index + 1;
      x = x * generator % prime;
      order++;
    } while (x !== 1 && order < prime - 1);
    if (order === prime - 1 && x === 1) return labels;
  }
  throw new Error('No primitive root found.');
}

const labels = labelsForPrime();
const doublingShift = labels[2] - 1;
function gcd(a, b) {
  while (b) [a, b] = [b, a % b];
  return a;
}
if (gcd(index, doublingShift) !== 1) throw new Error('Doubling must permute all cosets in one orbit.');

const products = new Uint32Array(index * index);
const unitCounts = new Uint16Array(index * index);
for (let j = 0; j < index; j++) {
  const shift = labels.indexOf(j + 1);
  for (let x = 1; x < prime; x++) {
    const a = labels[x] - 1;
    const b = labels[(x + prime - shift) % prime] - 1;
    if (b < 0) continue;
    products[a * index + b] ^= 1 << j;
    if (j === 0) unitCounts[a * index + b]++;
  }
}
for (let j = 0; j < index; j++) {
  let identity = 0;
  for (let i = 0; i < index; i++) identity ^= products[i * index + j];
  if (identity !== (1 << j) || products[j * index + j] !== (1 << ((j + doublingShift) % index))) {
    throw new Error('The binary coset representation failed its identity and square checks.');
  }
}

function byteTables(columns) {
  const table = new Uint32Array(160);
  for (let base = 0; base < 25; base += 5) {
    const offset = (base / 5) * 32;
    for (let word = 1; word < 32; word++) {
      const bit = word & -word;
      table[offset + word] = table[offset + (word ^ bit)] ^ (columns[base + bitIndex(bit)] ?? 0);
    }
  }
  return table;
}

function overlapsAtUnit() {
  const tables = Array.from({ length: index }, (_, i) => {
    const table = new Uint32Array(160);
    for (let base = 0; base < 25; base += 5) {
      const offset = (base / 5) * 32;
      for (let word = 1; word < 32; word++) {
        const bit = word & -word;
        const j = base + bitIndex(bit);
        const increment = j < index ? unitCounts[i * index + j] + unitCounts[j * index + i] : 0;
        table[offset + word] = table[offset + (word ^ bit)] + increment;
      }
    }
    return table;
  });
  const overlaps = new Uint16Array(full + 1);
  for (let mask = 1; mask <= full; mask++) {
    const bit = mask & -mask;
    const i = bitIndex(bit);
    const others = mask ^ bit;
    const table = tables[i];
    overlaps[mask] = overlaps[others] + unitCounts[i * index + i] + table[others & 31] +
      table[32 + ((others >>> 5) & 31)] + table[64 + ((others >>> 10) & 31)] +
      table[96 + ((others >>> 15) & 31)] + table[128 + (others >>> 20)];
  }
  return overlaps;
}

function choose(n, k) {
  if (k < 0 || k > n) return 0;
  let count = 1;
  for (let j = 1; j <= k; j++) count = count * (n - j + 1) / j;
  return count;
}

function sharedSize(a, b, width) {
  return (a + b - width) / 2;
}

function countPairs(a, b, width) {
  const shared = sharedSize(a, b, width);
  if (!Number.isInteger(shared)) return 0;
  return choose(index - width, shared) * choose(width, a - shared);
}

function partition() {
  const [a, b, c, d] = profile;
  let best;
  for (const levels of [[a, b, c, d], [c, d, a, b], [a, c, b, d], [b, d, a, c], [a, d, b, c], [b, c, a, d]]) {
    const [first, second, third, fourth] = levels;
    const widths = [];
    let cost = 0;
    for (let w = 0; w <= index; w++) {
      const left = countPairs(first, second, w);
      if (!left || !countPairs(third, fourth, index - w)) continue;
      widths.push(w);
      cost += choose(index, w) * left;
    }
    if (!best || cost < best.cost) best = { levels, widths, cost };
  }
  return best;
}

function subsetMasks(bits, size) {
  const subsets = new Uint32Array(choose(bits.length, size));
  let cursor = 0;
  function generate(start, count, mask) {
    if (count === 0) {
      subsets[cursor++] = mask;
      return;
    }
    for (let i = start; i <= bits.length - count; i++) generate(i + 1, count - 1, mask | bits[i]);
  }
  generate(0, size, 0);
  return subsets;
}

function rightMap(sum) {
  const other = full ^ sum;
  const columns = new Uint32Array(index);
  for (let m = sum; m; m &= m - 1) {
    const row = bitIndex(m & -m) * index;
    for (let j = 0; j < index; j++) columns[j] ^= products[row + j];
  }
  const basis = new Uint32Array(index);
  const pullback = new Uint32Array(index);
  let kernel = 0;
  for (let j = 0; j < index; j++) {
    columns[j] ^= rotate(1 << j, doublingShift);
    let v = 1 << j;
    let y = columns[j] ^ v;
    while (y) {
      const pivot = 31 - Math.clz32(y);
      if (!basis[pivot]) {
        basis[pivot] = y;
        pullback[pivot] = v;
        break;
      }
      y ^= basis[pivot];
      v ^= pullback[pivot];
    }
    if (y === 0) {
      if (kernel) throw new Error('Expected at most a one-dimensional binary kernel.');
      kernel = v;
    }
  }
  if (kernel !== other) throw new Error('The computed kernel differs from the prescribed sum.');

  function lift(y) {
    let result = 0;
    while (y) {
      const pivot = 31 - Math.clz32(y);
      if (basis[pivot]) {
        y ^= basis[pivot];
        result ^= pullback[pivot];
      } else {
        y ^= 1 << pivot;
        result ^= failure;
      }
    }
    return result;
  }
  const offset = lift(full ^ sum ^ rotate(sum, doublingShift));
  const table = byteTables(Array.from(columns, lift));
  return { offset, table };
}

const stop = () => Date.now() - started >= seconds * 1000 ||
  (values['stop-file'] !== undefined && existsSync(values['stop-file']));
const started = Date.now();
const output = values.output;
const { levels, widths } = partition();
const [first, second, third, fourth] = levels;
const overlap = overlapsAtUnit();
const rowSizes = orbit * profile.reduce((a, b) => a + b, 0);
const target = (rowSizes - prime) & 127;
const correlations = new Set();

function confirm(a, b, c, d) {
  correlations.clear();
  for (let shift = 0; shift < index; shift++) {
    const total = overlap[a] + overlap[b] + overlap[c] + overlap[d];
    if ((total & 127) !== target) return false;
    correlations.add(4 * (prime - rowSizes + total));
    a = rotate(a, 1); b = rotate(b, 1); c = rotate(c, 1); d = rotate(d, 1);
  }
  return true;
}

const report = { order: 4 * prime, prime, index, modulus: 512, support_profile: profile,
  method: 'binary_cyclotomic', search_order: levels, frobenius_shift: doublingShift,
  pairs_checked: 0, xor_buckets_checked: 0, binary_candidates: 0, next_mask: 0, status: 'UNKNOWN' };
if (existsSync(output)) {
  const previous = JSON.parse(readFileSync(output, 'utf8'));
  if (previous.prime !== prime || previous.index !== index || previous.method !== report.method ||
      JSON.stringify(previous.support_profile) !== JSON.stringify(profile) ||
      JSON.stringify(previous.search_order) !== JSON.stringify(levels)) throw new Error('Output belongs to another search.');
  Object.assign(report, previous);
}

function search() {
  if (report.status !== 'UNKNOWN') return;
  for (let sum = report.next_mask; sum <= full; sum++) {
    if ((sum & 4095) === 0 && stop()) return;
    if (!widths.includes(weight(sum))) continue;
    let representative = true;
    for (let rotated = rotate(sum, 1); rotated !== sum; rotated = rotate(rotated, 1)) {
      if (rotated >= sum) continue;
      representative = false;
      break;
    }
    if (!representative) continue;
    if ((report.xor_buckets_checked & 255) === 0 && stop()) return;
    const inside = [], outside = [];
    for (let j = 0; j < index; j++) ((sum & (1 << j)) ? inside : outside).push(1 << j);
    const shared = sharedSize(first, second, inside.length);
    const common = subsetMasks(outside, shared);
    const distinct = subsetMasks(inside, first - shared);
    const other = full ^ sum;
    const { offset, table } = rightMap(sum);
    report.xor_buckets_checked++;
    for (const x of common) {
      for (const y of distinct) {
        const a = x | y;
        const b = a ^ sum;
        if (first === second && a > b) continue;
        report.pairs_checked++;
        const t = offset ^ table[a & 31] ^ table[32 + ((a >>> 5) & 31)] ^ table[64 + ((a >>> 10) & 31)] ^
          table[96 + ((a >>> 15) & 31)] ^ table[128 + (a >>> 20)];
        if (t & failure) continue;
        const u = t ^ other;
        let c = t, d = u;
        if (weight(t) !== third || weight(u) !== fourth) {
          if (weight(u) !== third || weight(t) !== fourth) continue;
          c = u; d = t;
        }
        report.binary_candidates++;
        if (!confirm(a, b, c, d)) continue;
        Object.assign(report, { status: 'PROVED', masks: [a, b, c, d].map(mask => mask << 1),
          off_zero_autocorrelations: [...correlations].sort((x, y) => x - y), shifts_checked: prime - 1 });
        return;
      }
    }
    report.next_mask = sum + 1;
  }
  report.status = 'EXCLUDED';
}

search();
writeFileSync(`${output}.tmp`, `${JSON.stringify(report, null, 2)}\n`);
renameSync(`${output}.tmp`, output);
console.log(JSON.stringify(report));
