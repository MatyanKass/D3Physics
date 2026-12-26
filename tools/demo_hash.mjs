// The fingerprint of the demo's scene in the web version (build/demo/demo.wasm, made by tools/build_demo.sh), with the
// same script as examples/native/check.cpp: node tools/demo_hash.mjs [steps]. Both must print the same short number.
import { readFileSync } from 'node:fs';
const steps = Number(process.argv[2] ?? 240), mod = new WebAssembly.Module(readFileSync(new URL('../build/demo/demo.wasm', import.meta.url)));
const imports = {};
for (const i of WebAssembly.Module.imports(mod)) (imports[i.module] ??= {})[i.name] = () => 0;
const ex = new WebAssembly.Instance(mod, imports).exports;
ex._initialize?.();
ex.demo_init(0); ex.demo_rung(0);
const run = n => { for (let i = 0; i < n; i++) { ex.demo_input(1, 0, 0.1, 0, 0); ex.demo_step(); } };
run(steps / 2 | 0); ex.demo_blast(); ex.demo_crates(50); ex.demo_place(37, 0.1, -70, 0, 14); run(steps / 2 | 0);
console.log('scene, web: ' + (ex.demo_hash() >>> 0).toString(16).padStart(8, '0'));
