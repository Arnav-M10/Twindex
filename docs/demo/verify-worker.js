// Runs the Twindex exact checker inside Pyodide, off the main thread.
// Messages in:  {type: "init", wheel, pyodide}  |  {type: "check", id, text}
// Messages out: {type: "ready", ms} | {type: "result", id, verdict, reasons, ms, sha256}
//               | {type: "error", id, message}
let py = null;

async function init(wheelUrl, version) {
  const t0 = performance.now();
  importScripts(`https://cdn.jsdelivr.net/pyodide/v${version}/full/pyodide.js`);
  py = await loadPyodide();
  await py.loadPackage("micropip");
  const micropip = py.pyimport("micropip");
  await micropip.install.callKwargs(wheelUrl, { deps: false });
  py.runPython("import hashlib, json\nfrom twindex.checker import check_certificate\n" +
    "from twindex.certificate import loads_certificate_json");
  return Math.round(performance.now() - t0);
}

self.onmessage = async (event) => {
  const msg = event.data;
  try {
    if (msg.type === "init") {
      const ms = await init(msg.wheel, msg.pyodide);
      self.postMessage({ type: "ready", ms });
    } else if (msg.type === "check") {
      const t0 = performance.now();
      py.globals.set("cert_text", msg.text);
      const out = py.runPython(
        "r = check_certificate(loads_certificate_json(cert_text))\n" +
        "json.dumps({'verdict': r.verdict.value, 'reasons': list(r.reasons), " +
        "'sha256': hashlib.sha256(cert_text.encode('utf-8')).hexdigest()})");
      const res = JSON.parse(out);
      self.postMessage({ type: "result", id: msg.id, ms: Math.round(performance.now() - t0), ...res });
    }
  } catch (err) {
    self.postMessage({ type: "error", id: msg.id, message: String(err && err.message || err) });
  }
};
