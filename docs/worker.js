// BioFastq-A analysis worker: runs the WebAssembly core off the main thread.
// One worker is started per file and terminated afterwards, so the (grow-only)
// WebAssembly memory of a large file is returned to the browser.
import init, { Analysis } from './pkg/biofastq_a_wasm.js';

const ready = init();

self.onmessage = async (event) => {
  const { id, file, options } = event.data;
  try {
    await ready;
    self.postMessage({ id, stage: 'reading' });
    const bytes = new Uint8Array(await file.arrayBuffer());
    self.postMessage({ id, stage: 'analysing' });
    const a = new Analysis(bytes, file.name, JSON.stringify(options || {}));
    const result = {
      id,
      ok: true,
      sample: a.sample,
      command: a.command,
      elapsedMs: a.elapsedMs,
      summary: JSON.parse(a.summary()),
      html: a.html(),
      json: a.json(),
      tsv: a.tsv(),
      multiqc: a.multiqc(),
    };
    const transfer = [];
    if (a.hasOutput()) {
      self.postMessage({ id, stage: 'compressing' });
      const gz = a.outputGzip(4);
      result.output = gz;
      result.outputName = a.outputName(true);
      transfer.push(gz.buffer);
    }
    a.free();
    self.postMessage(result, transfer);
  } catch (err) {
    self.postMessage({ id, ok: false, error: String((err && err.message) || err) });
  }
};
