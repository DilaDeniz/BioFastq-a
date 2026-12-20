// End-to-end parity check: the WebAssembly build must produce the same JSON
// report and processed reads as the native CLI. The CLI is run with the
// command line the browser build generates for the options (the page's
// "copy CLI command"), so that command is checked too.
//
//   node wasm/tests/parity.mjs <pkg-dir> <biofastq-a binary> <input.fastq[.gz]>...
import { execFileSync } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';

const [pkgDir, bin, ...inputs] = process.argv.slice(2);
if (!pkgDir || !bin || inputs.length === 0) {
  console.error('usage: node parity.mjs <pkg-dir> <biofastq-a binary> <input>...');
  process.exit(2);
}
const pkg = path.resolve(pkgDir);
const wasm = await import(path.join(pkg, 'biofastq_a_wasm.js'));
await wasm.default({ module_or_path: fs.readFileSync(path.join(pkg, 'biofastq_a_wasm_bg.wasm')) });

// Options for the browser build.
const CASES = [
  {},
  { trim: true, polyG: 10, cutRight: true, minLength: 30 },
  { maxEe: 2, lowComplexity: 30, noKmer: true },
  { maxReads: 250, phred: 33 },
  { dedup: true, noAdapters: true, noTiles: true },
  { umi: 'read1:6:1', umiPrefix: 'RX', dedup: true, qualityTrim: 20, noDup: true },
  { removePhix: true, opticalDistance: 50 },
  { noComplexity: true, noPhix: true },
];

// Split a POSIX-shell command line as produced by the browser build
// (words separated by spaces, single quotes, '\'' for a literal quote).
function shellSplit(cmd) {
  const words = [];
  let cur = null;
  for (let i = 0; i < cmd.length; i++) {
    const c = cmd[i];
    if (c === "'") {
      const end = cmd.indexOf("'", i + 1);
      cur = (cur ?? '') + cmd.slice(i + 1, end);
      i = end;
    } else if (c === '\\') {
      cur = (cur ?? '') + cmd[++i];
    } else if (c === ' ') {
      if (cur !== null) words.push(cur);
      cur = null;
    } else cur = (cur ?? '') + c;
  }
  if (cur !== null) words.push(cur);
  return words;
}

// Fields that legitimately differ between two runs.
const VOLATILE = new Set(['generated', 'elapsed_seconds', 'processing_seconds', 'processing_time_seconds', 'command', 'trim_output_path', 'output_file']);

function scrub(v) {
  if (Array.isArray(v)) return v.map(scrub);
  if (v && typeof v === 'object') {
    const o = {};
    for (const k of Object.keys(v).sort()) if (!VOLATILE.has(k)) o[k] = scrub(v[k]);
    return o;
  }
  return v;
}

function diff(a, b, at = '$', out = []) {
  if (out.length >= 10) return out;
  if (typeof a !== typeof b || Array.isArray(a) !== Array.isArray(b) || (a === null) !== (b === null)) {
    out.push(`${at}: ${JSON.stringify(a)} != ${JSON.stringify(b)}`);
  } else if (a && typeof a === 'object') {
    const keys = new Set([...Object.keys(a), ...Object.keys(b)]);
    for (const k of keys) diff(a[k], b[k], `${at}.${k}`, out);
  } else if (a !== b) {
    out.push(`${at}: ${JSON.stringify(a)} != ${JSON.stringify(b)}`);
  }
  return out;
}

let failed = 0;
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'bfq-parity-'));
for (const input of inputs) {
  for (const opts of CASES) {
    const a = new wasm.Analysis(fs.readFileSync(input), input, JSON.stringify(opts));
    const web = JSON.parse(a.json());
    const words = shellSplit(a.command);
    if (words[0] !== 'biofastq-a' || words[1] !== input) throw new Error(`unexpected command: ${a.command}`);
    const flags = words.slice(2);
    const hasOutput = a.hasOutput();

    const out = fs.mkdtempSync(path.join(tmp, 'run-'));
    const procFlags = hasOutput ? ['--out1', path.join(out, 'trimmed.fastq.gz')] : [];
    execFileSync(bin, [input, '--headless', '-q', '--no-html', '-o', out, ...flags, ...procFlags], { stdio: 'inherit' });
    const jsonFile = fs.readdirSync(out).find((f) => f.endsWith('_report.json'));
    const cli = JSON.parse(fs.readFileSync(path.join(out, jsonFile), 'utf8'));

    let outputNote = '';
    if (hasOutput) {
      const zlib = await import('node:zlib');
      const cliReads = zlib.gunzipSync(fs.readFileSync(path.join(out, 'trimmed.fastq.gz')));
      const webReads = Buffer.from(a.outputPlain());
      if (!cliReads.equals(webReads)) {
        failed++;
        outputNote = ' (processed reads differ!)';
      } else outputNote = ` (processed reads identical, ${webReads.length} bytes)`;
    }
    a.free();

    const d = diff(scrub(cli), scrub(web));
    const label = `${path.basename(input)} ${flags.join(' ') || '(defaults)'}`;
    if (d.length) {
      failed++;
      console.log(`FAIL ${label}\n  ${d.join('\n  ')}`);
    } else {
      console.log(`ok   ${label}${outputNote}`);
    }
  }
}
fs.rmSync(tmp, { recursive: true, force: true });
if (failed) {
  console.error(`${failed} parity check(s) failed`);
  process.exit(1);
}
