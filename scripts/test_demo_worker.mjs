// Exercise the actual page client with deterministic workers and timers.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import vm from 'node:vm';

const html = readFileSync(new URL('../docs/demo/index.html', import.meta.url), 'utf8');
const client = html.slice(html.indexOf('function failWorker('), html.indexOf('async function certText'));
function setup() {
  const workers = [], timers = new Map(); let seq = 0;
  const context = vm.createContext({
    URL, Error, location: { href: 'https://example.test/demo/' },
    setTimeout: (fn) => { timers.set(++seq, fn); return seq; },
    clearTimeout: id => timers.delete(id),
    Worker: class {
      constructor() { workers.push(this); }
      postMessage(msg) { this.messages = [...(this.messages || []), msg]; }
      terminate() { this.terminated = true; }
    },
  });
  vm.runInContext(`let DATA = {wheel: 'test.whl', pyodide: '0.26.4'};
    let worker = null, workerReady = null, pending = new Map(), nextId = 1;
    let rejectInit = null, initTimer = null; const TIMEOUT_MS = 90000;
    ${client}`, context);
  return { context, workers, timers, check: () => vm.runInContext("check('{}')", context) };
}
test('initialization error rejects waiting checks and permits retry', async () => {
  const s = setup(); const first = s.check();
  const rejected = assert.rejects(first, /download failed/);
  s.workers[0].onmessage({ data: { type: 'error', message: 'download failed' } });
  await rejected;
  assert.ok(s.workers[0].terminated); assert.equal(s.timers.size, 0);
  const retry = s.check();
  s.workers[0].onerror({message: "stale worker failure"});
  assert.ok(!s.workers[1].terminated);
  s.workers[1].onmessage({ data: { type: 'ready', ms: 1 } });
  await Promise.resolve();
  s.workers[1].onmessage({ data: { type: 'result', id: 1, verdict: 'VALID' } });
  assert.equal((await retry).verdict, 'VALID'); assert.equal(s.timers.size, 0);
});
test('initialization timeout rejects all waiting callers', async () => {
  const s = setup(); const a = s.check(), b = s.check();
  const rejected = [assert.rejects(a, /initialization timed out/), assert.rejects(b, /initialization timed out/)];
  [...s.timers.values()][0](); await Promise.all(rejected);
  assert.ok(s.workers[0].terminated); assert.equal(s.timers.size, 0);
});
test('check timeout rejects every queued request and restarts worker', async () => {
  const s = setup(); const a = s.check(), b = s.check();
  s.workers[0].onmessage({ data: { type: 'ready' } }); await Promise.resolve();
  const rejected = [assert.rejects(a, /restarted/), assert.rejects(b, /restarted/)];
  [...s.timers.values()][0](); await Promise.all(rejected);
  assert.ok(s.workers[0].terminated); assert.equal(s.timers.size, 0);
});
test('worker runtime error rejects pending checks', async () => {
  const s = setup(); const a = s.check();
  s.workers[0].onmessage({ data: { type: 'ready' } }); await Promise.resolve();
  const rejected = assert.rejects(a, /runtime crashed/);
  s.workers[0].onerror({message: 'runtime crashed'}); await rejected;
  assert.equal(s.timers.size, 0);
});


test('displayed certified lower bounds round down exactly', () => {
  const fn = html.slice(html.indexOf('function lowerText('), html.indexOf('let DATA ='));
  const ctx = vm.createContext({}); vm.runInContext(fn, ctx);
  assert.equal(vm.runInContext('lowerText("999/1000")', ctx), '0.99');
  assert.equal(vm.runInContext('lowerText("1999/1000", 2n)', ctx), '0.99');
  assert.equal(vm.runInContext('lowerText("20")', ctx), '20.00');
});
