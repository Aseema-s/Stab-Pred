// Exercise the browser-only engine from the actual HTML, without DOM or network.
'use strict';
const fs = require('node:fs');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const html = fs.readFileSync('index.html', 'utf8');
const script = html.match(/<script>([\s\S]*?)<\/script>/)[1];
new vm.Script(script); // Syntax check for the entire interactive workbench.
const engine = script.slice(0, script.indexOf('const $=id'));
const context = vm.createContext({});
vm.runInContext(engine + `
this.screen = screenLocal;
this.stats = valenceStats;
`, context);
const spec = (value, type='formula') => ({type,value});
const w = context.screen([spec('H2'), spec('O')]);
const water = w.groups.find(g => g.formula === 'H2O').candidates[0];
assert.equal(water.edges.length, 2);
assert.ok(Math.abs(water.score + .9238795325) < 1e-8);
assert.equal(context.stats(water).remaining, 0);
assert.equal(context.screen([spec('C2H4O')]).groups[0].candidates.length, 3);
for (const [formula,order] of [['O2',2],['N2',3]]) assert.equal(context.screen([spec(formula)]).groups[0].candidates[0].edges[0][2],order);
for (const g of ['He','Ne','Ar','Kr','Xe','Rn','Og']) assert.throws(()=>context.screen([spec(g)]), /Noble gas/);
assert.throws(()=>context.screen([spec('H9')]),/8 explicit/);
assert.throws(()=>context.screen([spec('C6')]),/5 non-hydrogen/);
assert.throws(()=>context.screen([spec('NaCl')]),/Unsupported/);
assert.throws(()=>context.screen([spec('O','smiles')]),/requires Python/);
assert.equal(context.screen([spec('H2'),spec('H2'),spec('O')]).groups.find(g=>g.formula==='H2O').sources.length,2);
console.log('Browser graph engine: water, combinations, isomers, valence, double/triple bonds and scope checks passed.');
