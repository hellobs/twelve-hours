/**
 * 《一条消息的十二小时》离线模型检验与反事实归因实验
 * 运行方式：node experiments/run_all.js
 * 无第三方依赖；直接从仓库根目录 index.html 提取与页面一致的模型代码运行，
 * 结果写入同目录 results.json。不修改 index.html 的任何默认参数。
 */
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const ROOT = path.resolve(__dirname, '..');
const html = fs.readFileSync(path.join(ROOT, 'index.html'), 'utf8');
const core = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]).pop();
let slice = core.slice(core.indexOf('const CFG ='), core.indexOf('/* ---------- 渲染'));

const TALK_LINE = 'if(randAt(sim.seedIv, 3, sim.tick, iv.id, cur.id) >= clamp(p, 0.02, 0.97)) continue;';
if (!slice.includes(TALK_LINE)) throw new Error('未找到劝说判定代码，请检查 index.html 是否变动');
const sliceConfParam = slice.replace(/0\.20 \* nd\.conf \* conf/g, 'globalThis.W_CONF * nd.conf * conf');

function createEnv(deterministicTarget = false) {
  let s = sliceConfParam;
  if (deterministicTarget) {
    s = s.replace(TALK_LINE, 'if(cur.d > 0 && randAt(sim.seedIv, 3, sim.tick, iv.id, cur.id) >= clamp(p, 0.02, 0.97)) continue;');
  }
  const code = s + `
    let quietSim = false;
    function addRipple(){}
    globalThis.ENV = {
      CFG, makeParams, buildNetwork, newSim, step, applyTalk, isAware, randAt, sigmoid, clamp,
      setConfW: w => { globalThis.W_CONF = w; },
      setRunParams: rp => { runParams = rp; },
      getRunParams: () => runParams,
      getAdj: () => adj,
      getDeg: () => deg,
      runSpread: function(spreadSeed, ivList){
        const s = newSim(spreadSeed);
        s.interventions = (ivList || []).map(iv=>({at:iv.at, type:'person', id:iv.id, done:false}));
        for(let i=0;i<CFG.TICKS && !s.ended;i++) step(s);
        let reach = 0, everShared = 0;
        for(let i=0;i<CFG.N;i++){
          if(isAware(s.state[i])) reach++;
          if(s.state[i]===2 || s.state[i]===3 || s.state[i]===4) everShared++;
        }
        return { reach, shares: s.shares, peak: s.peak, everShared };
      }
    };
  `;
  const ctx = { console, Math, Array, Set, Map, Uint8Array, Int16Array, performance, globalThis: null };
  ctx.globalThis = ctx;
  ctx.W_CONF = 0.20;
  vm.createContext(ctx);
  vm.runInContext(code, ctx);
  return ctx.ENV;
}

const ENV = createEnv(false);
const DET = createEnv(true);
const BASE = 20270223;

for (const e of [ENV, DET]) {
  e.CFG.SEED = BASE;
  e.buildNetwork();
  e.setRunParams(e.makeParams('class', 0.55));
  e.CFG.MAX_ATTEMPTS = 7;
  e.setConfW(0.20);
}
const N = ENV.CFG.N;
const deg = ENV.getDeg();
const adj = ENV.getAdj();
const hub = deg.indexOf(Math.max(...deg));
const top3 = deg.map((d, i) => [d, i]).sort((a, b) => b[0] - a[0]).slice(0, 3).map(x => x[1]);

function mulberry(seed) {
  return function() {
    let t = seed += 0x6D2B79F5;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
function hashU(seed, a, b) {
  let h = (seed ^ Math.imul(a + 1, 0x9e3779b1) ^ Math.imul(b + 1, 0x85ebca6b)) >>> 0;
  h ^= h >>> 16; h = Math.imul(h, 0x7feb352d); h ^= h >>> 15; h = Math.imul(h, 0x846ca68b); h ^= h >>> 16;
  return (h >>> 0) / 4294967296;
}
function mean(a) { return a.reduce((x, y) => x + y, 0) / a.length; }
function variance(a) { const m = mean(a); return a.reduce((s, x) => s + (x - m) ** 2, 0) / (a.length - 1); }
function cov(a, b) { const ma = mean(a), mb = mean(b); return a.reduce((s, x, i) => s + (x - ma) * (b[i] - mb), 0) / (a.length - 1); }
function r1(x) { return +x.toFixed(1); }
function r2(x) { return +x.toFixed(2); }
function stats(arr) {
  const m = mean(arr), sd = Math.sqrt(variance(arr));
  return { mean: r1(m), sd: r1(sd), min: Math.min(...arr), max: Math.max(...arr), ci95: r1(1.96 * sd / Math.sqrt(arr.length)) };
}


const results = { meta: { seed: BASE, ticks: ENV.CFG.TICKS, hours: ENV.CFG.HOURS, spreadSeedsEnsemble: 'BASE + k*1013, k=0..29' } };

// 0. Fidelity self-check (must match page's default outputs)
{
  const b = ENV.runSpread(BASE, []).reach;
  if (b !== 346) throw new Error(`对拍失败：基线 reach=${b}，预期 346`);
  const checkPlan = [{ at: 20, id: 120 }, { at: 50, id: 13 }, { at: 80, id: 236 }];
  const r3 = ENV.runSpread(BASE, checkPlan).reach;
  const r2 = ENV.runSpread(BASE, checkPlan.slice(1)).reach;
  if (r3 !== 343 || r2 !== 322) throw new Error(`对拍失败：r3=${r3}, r2=${r2}`);
  results.fidelity = { defaultBaseReach: b, defaultThreeTalkReach: r3, dropFirstTalkReach: r2 };
}
console.log('[0] 对拍通过：默认基线 346，三次干预 343，拿掉第一次 322');

// 1. IC / LT comparisons & monotonicity
{
  function icLive(p, seed, blockedId) {
    const seen = new Uint8Array(N), q = [];
    for (const s of ENV.getRunParams().seeds) if (s !== blockedId && !seen[s]) { seen[s] = 1; q.push(s); }
    for (let h = 0; h < q.length; h++) {
      const s = q[h];
      for (const n of adj[s]) {
        if (n === blockedId || seen[n]) continue;
        if (hashU(seed, s, n) < p) { seen[n] = 1; q.push(n); }
      }
    }
    let c = 0; for (let i = 0; i < N; i++) c += seen[i];
    return c;
  }
  const bestP = 0.13;
  const ic30 = Array.from({ length: 30 }, (_, k) => icLive(bestP, BASE + k * 1013, -1));
  let icNeg = 0, icRed = 0;
  for (let k = 0; k < 100; k++) {
    const b = icLive(bestP, 40000 + k * 53, -1), m = icLive(bestP, 40000 + k * 53, hub);
    if (m > b) icNeg++;
    icRed += (b - m);
  }

  function ltGraph(thetaArr, initSeeds, blocked) {
    const active = new Uint8Array(N);
    for (const s of initSeeds) if (s !== blocked) active[s] = 1;
    for (let it = 0; it < 240; it++) {
      const toAdd = [];
      for (let i = 0; i < N; i++) {
        if (active[i] || i === blocked) continue;
        let sum = 0;
        for (const nb of adj[i]) if (active[nb]) sum += 1 / adj[i].length;
        if (sum >= thetaArr[i]) toAdd.push(i);
      }
      if (!toAdd.length) break;
      for (const i of toAdd) active[i] = 1;
    }
    return active.reduce((a, b) => a + b, 0);
  }
  const bestTh = 0.76;
  const ltEval = [], ltRed = []; let ltNeg = 0;
  for (let k = 0; k < 100; k++) {
    const r = mulberry(70000 + k * 41);
    const initSeeds = [];
    while (initSeeds.length < 2) { const id = Math.floor(r() * N); if (!initSeeds.includes(id)) initSeeds.push(id); }
    const theta = Array.from({ length: N }, () => r() * bestTh);
    const b = ltGraph(theta, initSeeds, -1), m = ltGraph(theta, initSeeds, hub);
    if (k < 30) ltEval.push(b);
    ltRed.push(b - m);
    if (m > b) ltNeg++;
  }
  results.classicComparison = {
    note: 'IC 用活边图可达集；LT 用不可逆单调阈值更新，入边权重 1/deg(i)。干预方式为封禁度数最高节点，保证单调性成立。',
    ABM_fixed30: stats(Array.from({ length: 30 }, (_, k) => ENV.runSpread(BASE + k * 1013, []).reach)),
    IC: { params: `p=${bestP}（同一初始班群）`, fixed30: stats(ic30), hubBlocked100: { meanReduce: r2(icRed / 100), backfireCount: icNeg } },
    LT: { params: `thetaMax=${bestTh}，初始随机 2 个节点`, fixed30: stats(ltEval), hubRemoved100: { meanReduce: r2(ltRed.reduce((a, b) => a + b, 0) / 100), backfireCount: ltNeg } }
  };
}
console.log('[1] IC / LT 对比与单调性完成');

// 2. Phase map (attempt cap K x conformity weight wConf) and 100-seed paired estimates
{
  const grid = [];
  for (const w of [0, 0.10, 0.20, 0.30, 0.40]) {
    for (const k of [3, 5, 7, 10, 15, 999]) {
      ENV.CFG.MAX_ATTEMPTS = k;
      ENV.setConfW(w);
      const ds = [];
      for (let s = 0; s < 30; s++) {
        const sp = BASE + s * 1013;
        const b = ENV.runSpread(sp, []).reach;
        const m = ENV.runSpread(sp, [{ at: 20, id: hub }]).reach;
        ds.push(b - m);
      }
      let pos = 0, zero = 0, neg = 0;
      for (const d of ds) { if (d > 0) pos++; else if (d === 0) zero++; else neg++; }
      grid.push({ wConf: w, K: k === 999 ? '无上限' : k, KValue: k, meanDiff: r1(mean(ds)), ci95: r1(1.96 * Math.sqrt(variance(ds)) / Math.sqrt(30)), reduce: pos, unchanged: zero, backfire: neg });
    }
  }
  ENV.CFG.MAX_ATTEMPTS = 7; ENV.setConfW(0.20);

  function evalPair(engine, ivFn, n) {
    const ds = []; let pos = 0, zero = 0, neg = 0, maxRev = 0;
    for (let s = 0; s < n; s++) {
      const sp = BASE + s * 1013;
      const b = engine.runSpread(sp, []).reach;
      const m = engine.runSpread(sp, ivFn(s)).reach;
      const d = b - m; ds.push(d);
      if (d > 0) pos++; else if (d === 0) zero++; else { neg++; maxRev = Math.max(maxRev, -d); }
    }
    return { N: n, meanDiff: r2(mean(ds)), ci95: r2(1.96 * Math.sqrt(variance(ds)) / Math.sqrt(n)), reduce: pos, unchanged: zero, backfire: neg, backfirePct: r1(neg / n * 100), maxReverse: maxRev };
  }
  results.backfire = {
    hubTalkTick20_100: evalPair(ENV, () => [{ at: 20, id: hub }], 100),
    top3Hubs_100: evalPair(ENV, () => [{ at: 20, id: top3[0] }, { at: 40, id: top3[1] }, { at: 60, id: top3[2] }], 100),
    hubLateTick160_100: evalPair(ENV, () => [{ at: 160, id: hub }], 100),
    detTargetHub1_100: evalPair(DET, () => [{ at: 20, id: hub }], 100),
    detTargetTop3_100: evalPair(DET, () => [{ at: 20, id: top3[0] }, { at: 40, id: top3[1] }, { at: 60, id: top3[2] }], 100),
    phaseGrid: grid
  };
}
console.log('[2] 反向放大相图与 100 组配对检验完成');

// 3. Shapley necessity (fresh cache per plan!) + signature phase-flip case
{
  const rnd = mulberry(424242);
  const ranked = deg.map((d, i) => [d, i]).sort((a, b) => b[0] - a[0]);
  const plans = [];
  for (let p = 0; p < 24; p++) {
    const pick = arr => arr[Math.floor(rnd() * arr.length)][1];
    const a = Math.floor(rnd() * 80) + 12, b = Math.floor(rnd() * 35) + 38, c = Math.floor(rnd() * 40) + 80;
    plans.push([
      { at: a, id: pick(ranked.slice(0, 30)) },
      { at: b, id: pick(ranked.slice(0, 150)) },
      { at: c, id: pick(ranked.slice(0, 600)) }
    ]);
  }
  let nonzeroGap = 0, gapGt5 = 0, sumAbsGap = 0, maxGap = 0;
  let shVsSoloSum = 0, nSh = 0, rankMisSolo = 0, rankMisSeq = 0, nonTied = 0, signFlip = 0;

  function shapleyAt(ivList, save) {
    return [0, 1, 2].map(j => {
      const others = [0, 1, 2].filter(x => x !== j);
      const subs = [[], [others[0]], [others[1]], others];
      const w = [1 / 3, 1 / 6, 1 / 6, 1 / 3];
      let s = 0;
      for (let k = 0; k < 4; k++) s += w[k] * (save(subs[k].concat([j])) - save(subs[k]));
      return s;
    });
  }

  for (let s = 0; s < 10; s++) {
    const sp = BASE + s * 1013;
    const baseReach = ENV.runSpread(sp, []).reach;
    for (let pIdx = 0; pIdx < plans.length; pIdx++) {
      const cur = plans[pIdx];
      const vRaw = idxs => {
        const k = idxs.slice().sort((x, y) => x - y).join(',');
        if (!vRaw.cache) vRaw.cache = new Map();
        if (!vRaw.cache.has(k)) vRaw.cache.set(k, idxs.length ? ENV.runSpread(sp, idxs.map(i => cur[i])).reach : baseReach);
        return vRaw.cache.get(k);
      };
      const save = idxs => baseReach - vRaw(idxs);
      const J = save([0, 1, 2]);
      const solos = [0, 1, 2].map(j => save([j]));
      const sumSolo = solos[0] + solos[1] + solos[2];
      const gap = J - sumSolo;
      sumAbsGap += Math.abs(gap);
      if (gap !== 0) nonzeroGap++;
      if (Math.abs(gap) > 5) gapGt5++;
      maxGap = Math.max(maxGap, Math.abs(gap));

      const seq = [vRaw([]) - vRaw([0]), vRaw([0]) - vRaw([0, 1]), vRaw([0, 1]) - vRaw([0, 1, 2])];
      const phi = shapleyAt(cur, save);
      for (let j = 0; j < 3; j++) {
        shVsSoloSum += Math.abs(phi[j] - solos[j]);
        if ((solos[j] > 0.5 && phi[j] < -0.5) || (solos[j] < -0.5 && phi[j] > 0.5)) signFlip++;
      }
      nSh += 3;
      const hasTie = Math.abs(phi[0] - phi[1]) < 1e-6 || Math.abs(phi[1] - phi[2]) < 1e-6 || Math.abs(phi[0] - phi[2]) < 1e-6;
      if (!hasTie) {
        nonTied++;
        const argmax = a => a.indexOf(Math.max(...a));
        if (argmax(solos) !== argmax(phi)) rankMisSolo++;
        if (argmax(seq) !== argmax(phi)) rankMisSeq++;
      }
    }
  }
  // Extreme phase-flip example (direct uncached calls)
  const spEx = 20273262;
  const exPlan = [{ at: 33, id: 286 }, { at: 50, id: 418 }, { at: 114, id: 37 }];
  const rNone = ENV.runSpread(spEx, []);
  const rOnly0 = ENV.runSpread(spEx, [exPlan[0]]);
  const rOnly1 = ENV.runSpread(spEx, [exPlan[1]]);
  const rBoth01 = ENV.runSpread(spEx, [exPlan[0], exPlan[1]]);
  results.shapleyNecessity = {
    plansEvaluated: 240,
    nonzeroGapPct: r1(nonzeroGap / 240 * 100),
    gapGt5Pct: r1(gapGt5 / 240 * 100),
    meanAbsGap: r2(sumAbsGap / 240),
    maxAbsGap: maxGap,
    meanAbsPhiMinusSolo: r2(shVsSoloSum / nSh),
    nonTiedShapleyPlans: nonTied,
    soloArgmaxMismatchPct: r1(rankMisSolo / nonTied * 100),
    seqOrderArgmaxMismatchPct: r1(rankMisSeq / nonTied * 100),
    signFlipBetweenSoloAndShapleyCount: signFlip,
    totalTalkComponents: nSh,
    phaseFlipExample: {
      spreadSeed: spEx,
      plan: exPlan.map(iv => ({ hour: r1(iv.at / ENV.CFG.TICKS * ENV.CFG.HOURS), id: iv.id })),
      none: rNone, only0: rOnly0, only1: rOnly1, both01: rBoth01,
      sumSoloSave: (rNone.reach - rOnly0.reach) + (rNone.reach - rOnly1.reach),
      jointSave: rNone.reach - rBoth01.reach
    }
  };
}
console.log('[3] Shapley 必要性检验完成');

// 4. CRN variance reduction
{
  const B = [], I = [];
  for (let s = 0; s < 100; s++) {
    const sp = 50000 + s * 7919;
    B.push(ENV.runSpread(sp, []).reach);
    I.push(ENV.runSpread(sp, [{ at: 20, id: hub }]).reach);
  }
  const varB = variance(B), varI = variance(I), covBI = cov(B, I);
  const rho = covBI / Math.sqrt(varB * varI);
  const varPaired = varB + varI - 2 * covBI, varUnpaired = varB + varI;
  results.crn = {
    nPairs: 100, meanB: r1(mean(B)), meanI: r1(mean(I)),
    varB: r1(varB), varI: r1(varI), correlation: r2(rho),
    pairedVarDiff: r1(varPaired), unpairedVarDiff: r1(varUnpaired),
    ciWidthRatio: r2(Math.sqrt(varPaired / varUnpaired)),
    ciNarrowerPct: r1((1 - Math.sqrt(varPaired / varUnpaired)) * 100)
  };
}
console.log('[4] 共用随机数方差缩减检验完成');

const outPath = path.join(__dirname, 'results.json');
fs.writeFileSync(outPath, JSON.stringify(results, null, 2), 'utf8');
console.log('结果已写入', outPath);
