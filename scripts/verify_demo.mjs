// Replay the BUILT demo wheel in the browser's exact Pyodide version.
// Usage: PYODIDE_MODULE=/path/to/pyodide.mjs node scripts/verify_demo.mjs site/demo
import assert from 'node:assert/strict';
import { readFile, readdir } from 'node:fs/promises';
import path from 'node:path';
import { pathToFileURL } from 'node:url';

const root = path.resolve(process.argv[2] || 'site/demo');
const data = JSON.parse(await readFile(path.join(root, 'demo-data.json'), 'utf8'));
const expected = JSON.parse(await readFile(path.join(root, 'expected-verdicts.json'), 'utf8'));
const files = (await readdir(path.join(root, 'certs'))).filter(n => n.endsWith('.json')).sort();
assert.deepEqual(files, Object.keys(expected).sort(), 'every demo certificate needs an expected verdict');
const references = [
  ...data.flu.steps.map(s => s.certificate),
  ...data.gallery.map(s => s.certificate),
  ...data.flu.next.hindsight.map(s => s.certificate),
  data.flu.consistent_certificate, data.flu.extended_certificate,
];
for (const name of references) assert.ok(name in expected, `missing certificate: ${name}`);
const moduleUrl = process.env.PYODIDE_MODULE
  ? pathToFileURL(path.resolve(process.env.PYODIDE_MODULE)).href : 'pyodide';
const { loadPyodide } = await import(moduleUrl);
const py = await loadPyodide();
assert.equal(py.version, data.pyodide, 'CI must use the browser Pyodide version');
const wheel = await readFile(path.join(root, 'wheels', data.wheel));
py.unpackArchive(new Uint8Array(wheel), 'zip', { extractDir: '/demo-wheel' });
py.runPython(`
import sys, json
sys.path.insert(0, '/demo-wheel')
from twindex.checker import check_certificate
assert 'numpy' not in sys.modules
`);
for (const name of files) {
  py.globals.set('cert_text', await readFile(path.join(root, 'certs', name), 'utf8'));
  const actual = py.runPython('check_certificate(json.loads(cert_text)).verdict.value');
  assert.equal(actual, expected[name], `${name}: expected ${expected[name]}, got ${actual}`);
  console.log(`${actual} ${name}`);
}
py.runPython("assert 'numpy' not in sys.modules");
console.log(`Replayed ${files.length} certificates with Pyodide ${py.version} and ${data.wheel}`);
