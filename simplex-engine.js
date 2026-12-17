/*
 * SIMPLEX SOLVER — mathematical engine (no UI code).
 *
 * Classroom convention implemented exactly:
 *   - <= constraints get slack variables s1..sm
 *   - bottom (objective) row:  -c1, -c2, ..., -cn, 0, ..., 0, 1, 0
 *     (columns: decision vars, slack vars, Z, RHS)
 *   - pivot column = most negative entry of the bottom row
 *   - ratio test uses ONLY strictly positive pivot-column entries
 *   - Gauss-Jordan pivoting
 *   - stop when no negative entries remain in the bottom row
 * Minimization is solved by the textbook dual method:
 *   coefficient matrix -> transpose -> dual maximization -> read the
 *   primal solution from the bottom row under the slack columns.
 *
 * All arithmetic uses exact rational numbers (BigInt fractions).
 */
(function (root) {
  'use strict';

  /* ------------------------------------------------------------------ */
  /* Exact fractions                                                     */
  /* ------------------------------------------------------------------ */
  function bgcd(a, b) {
    if (a < 0n) a = -a;
    if (b < 0n) b = -b;
    while (b) { const t = a % b; a = b; b = t; }
    return a;
  }

  class Fr {
    constructor(n, d) {
      if (d === undefined) d = 1n;
      if (d === 0n) throw new Error('Division by zero');
      if (d < 0n) { n = -n; d = -d; }
      const g = bgcd(n, d) || 1n;
      this.n = n / g;
      this.d = d / g;
    }
    static of(v) {
      if (v instanceof Fr) return v;
      if (typeof v === 'bigint') return new Fr(v, 1n);
      if (typeof v === 'number') {
        if (!Number.isFinite(v)) throw new Error('Not a finite number');
        if (Number.isInteger(v)) return new Fr(BigInt(v), 1n);
        const p = Fr.parse(v.toFixed(12).replace(/0+$/, ''));
        return p;
      }
      const p = Fr.parse(v);
      if (!p) throw new Error('Cannot read number: ' + v);
      return p;
    }
    /* Accepts "3", "-2.5", ".75", "3/4", "-1/2", "1.5/2". Returns null if invalid. */
    static parse(s) {
      if (s === null || s === undefined) return null;
      s = String(s).trim().replace(/\s+/g, '').replace(/−/g, '-');
      if (s === '') return null;
      const num = '([+-]?(?:\\d+\\.?\\d*|\\.\\d+))';
      const m = s.match(new RegExp('^' + num + '(?:/' + num + ')?$'));
      if (!m) return null;
      const dec = (t) => {
        let sign = 1n;
        if (t[0] === '-') { sign = -1n; t = t.slice(1); } else if (t[0] === '+') t = t.slice(1);
        const [ip, fp = ''] = t.split('.');
        const digits = (ip || '0') + fp;
        return new Fr(sign * BigInt(digits), 10n ** BigInt(fp.length));
      };
      const a = dec(m[1]);
      if (m[2] === undefined) return a;
      const b = dec(m[2]);
      if (b.isZero()) return null;
      return a.div(b);
    }
    add(o) { o = Fr.of(o); return new Fr(this.n * o.d + o.n * this.d, this.d * o.d); }
    sub(o) { o = Fr.of(o); return new Fr(this.n * o.d - o.n * this.d, this.d * o.d); }
    mul(o) { o = Fr.of(o); return new Fr(this.n * o.n, this.d * o.d); }
    div(o) { o = Fr.of(o); if (o.n === 0n) throw new Error('Division by zero'); return new Fr(this.n * o.d, this.d * o.n); }
    neg() { return new Fr(-this.n, this.d); }
    cmp(o) { o = Fr.of(o); const l = this.n * o.d, r = o.n * this.d; return l < r ? -1 : l > r ? 1 : 0; }
    eq(o) { return this.cmp(o) === 0; }
    lt(o) { return this.cmp(o) < 0; }
    gt(o) { return this.cmp(o) > 0; }
    isZero() { return this.n === 0n; }
    isNeg() { return this.n < 0n; }
    isPos() { return this.n > 0n; }
    isInt() { return this.d === 1n; }
    toNumber() { return Number(this.n) / Number(this.d); }
    toString() { return this.d === 1n ? String(this.n) : this.n + '/' + this.d; }
    toTex() {
      if (this.d === 1n) return String(this.n);
      const a = this.n < 0n ? -this.n : this.n;
      return (this.n < 0n ? '-' : '') + '\\frac{' + a + '}{' + this.d + '}';
    }
    /* "approx" decimal string for non-integers */
    toDecimal(places) {
      if (places === undefined) places = 4;
      const v = this.toNumber();
      return String(Math.round(v * 10 ** places) / 10 ** places);
    }
  }
  const ZERO = new Fr(0n), ONE = new Fr(1n);

  /* ------------------------------------------------------------------ */
  /* Helpers                                                             */
  /* ------------------------------------------------------------------ */
  function transpose(M) {
    if (!M.length) return [];
    return M[0].map((_, j) => M.map((row) => row[j]));
  }
  const cloneT = (T) => T.map((r) => r.slice());

  /* Parse raw string inputs from the UI. raw = {c:[str], A:[[str]], b:[str]} */
  function parseProblem(raw) {
    const errors = [];
    const read = (v, where) => {
      const f = Fr.parse(v);
      if (!f) errors.push(where + ': "' + (v === '' ? '(empty)' : v) + '" is not a number. Use forms like 3, -2.5 or 3/4.');
      return f || ZERO;
    };
    const c = raw.c.map((v, j) => read(v, 'Objective coefficient of x' + (j + 1)));
    const A = raw.A.map((row, i) => row.map((v, j) => read(v, 'Constraint ' + (i + 1) + ', coefficient of x' + (j + 1))));
    const b = raw.b.map((v, i) => read(v, 'Right-hand side of constraint ' + (i + 1)));
    return { ok: errors.length === 0, errors, c, A, b };
  }

  /* ------------------------------------------------------------------ */
  /* MODULE 1: maximization (teacher's 8-step algorithm)                 */
  /* ------------------------------------------------------------------ */
  /*
   * problem: { c:[Fr], A:[[Fr]], b:[Fr] }  — maximize c·x s.t. Ax <= b, x >= 0
   * opts: { v:'x', s:'s', z:'Z' } variable naming
   */
  function solveMax(problem, opts) {
    opts = Object.assign({ v: 'x', s: 's', z: 'Z', maxIter: 60 }, opts || {});
    const c = problem.c.map(Fr.of), A = problem.A.map((r) => r.map(Fr.of)), b = problem.b.map(Fr.of);
    const n = c.length, m = b.length;
    const labels = [];
    for (let j = 0; j < n; j++) labels.push(opts.v + (j + 1));
    for (let i = 0; i < m; i++) labels.push(opts.s + (i + 1));
    const zCol = n + m, rhsCol = n + m + 1;
    const varCount = n + m; // columns eligible for pivoting

    const result = {
      kind: 'max', n, m, labels, zLabel: opts.z, vName: opts.v, sName: opts.s,
      zCol, rhsCol, c, A, b, steps: [], checks: [], status: null, message: '', solution: null,
    };

    // Standard-form requirement for the ordinary simplex start: b >= 0
    const negB = b.map((v, i) => (v.isNeg() ? i + 1 : 0)).filter(Boolean);
    if (negB.length) {
      result.status = 'invalid';
      result.message = 'Constraint ' + negB.join(', ') + ' has a negative right-hand side. The ordinary simplex method starts at the origin, which is only feasible when every b_i >= 0. Multiply such a constraint by -1 only if you can then keep a <= sign; otherwise this problem needs the two-phase or Big-M method, which is outside this classroom algorithm.';
      return result;
    }

    // Step 2-3: build initial tableau
    const T = [];
    for (let i = 0; i < m; i++) {
      const row = [];
      for (let j = 0; j < n; j++) row.push(A[i][j]);
      for (let k = 0; k < m; k++) row.push(k === i ? ONE : ZERO);
      row.push(ZERO); // Z column
      row.push(b[i]);
      T.push(row);
    }
    const bottom = [];
    for (let j = 0; j < n; j++) bottom.push(c[j].neg());
    for (let k = 0; k < m; k++) bottom.push(ZERO);
    bottom.push(ONE);
    bottom.push(ZERO);
    T.push(bottom);
    let basis = [];
    for (let i = 0; i < m; i++) basis.push(n + i);

    let cur = T;
    for (let iter = 0; iter <= opts.maxIter; iter++) {
      const step = { T: cloneT(cur), basis: basis.slice(), analysis: null };
      result.steps.push(step);
      const bot = cur[m];

      // Step 4: most negative entry of the bottom row (variable columns only)
      let q = -1;
      for (let j = 0; j < varCount; j++) {
        if (bot[j].isNeg() && (q === -1 || bot[j].lt(bot[q]))) q = j;
      }
      if (q === -1) { result.status = 'optimal'; break; }
      if (iter === opts.maxIter) {
        result.status = 'iteration-limit';
        result.message = 'Stopped after ' + opts.maxIter + ' iterations without reaching optimality (possible cycling).';
        break;
      }
      const ties = [];
      for (let j = 0; j < varCount; j++) if (bot[j].eq(bot[q])) ties.push(j);

      // Step 5: ratio test (strictly positive entries only)
      const ratios = [];
      let p = -1;
      for (let i = 0; i < m; i++) {
        const a = cur[i][q], rhs = cur[i][rhsCol];
        if (a.isPos()) {
          const r = rhs.div(a);
          ratios.push({ row: i, entry: a, rhs, ratio: r, valid: true, reason: '' });
          if (p === -1 || r.lt(ratios.find((x) => x.row === p).ratio)) p = i;
        } else {
          ratios.push({ row: i, entry: a, rhs, ratio: null, valid: false, reason: a.isZero() ? 'entry is 0 — skipped' : 'entry is negative — skipped' });
        }
      }
      const analysis = { pivotCol: q, colTies: ties, bottomEntry: bot[q], ratios, pivotRow: p, pivotElement: null, ops: [], rowTies: [] };
      step.analysis = analysis;

      if (p === -1) {
        result.status = 'unbounded';
        result.message = 'Every entry in the pivot column (' + labels[q] + ') is zero or negative, so no ratio can be formed. ' + labels[q] + ' can increase without limit while all constraints stay satisfied: the objective function is unbounded and there is no maximum.';
        break;
      }
      const minR = ratios.find((x) => x.row === p).ratio;
      analysis.rowTies = ratios.filter((x) => x.valid && x.ratio.eq(minR)).map((x) => x.row);

      // Step 6: pivot element
      const piv = cur[p][q];
      analysis.pivotElement = piv;

      // Step 7: Gauss-Jordan
      const next = cloneT(cur);
      const scale = ONE.div(piv);
      next[p] = cur[p].map((v) => v.mul(scale));
      analysis.ops.push({ row: p, kind: 'scale', factor: scale, before: cur[p].slice(), after: next[p].slice() });
      for (let i = 0; i <= m; i++) {
        if (i === p) continue;
        const f = cur[i][q];
        if (f.isZero()) {
          analysis.ops.push({ row: i, kind: 'none', factor: ZERO, before: cur[i].slice(), after: cur[i].slice() });
          continue;
        }
        next[i] = cur[i].map((v, j) => v.sub(f.mul(next[p][j])));
        analysis.ops.push({ row: i, kind: 'elim', factor: f, before: cur[i].slice(), pivotRow: next[p].slice(), after: next[i].slice() });
      }
      basis = basis.slice();
      basis[p] = q;

      // Validate the pivot
      const unit = next.every((row, i) => (i === p ? row[q].eq(ONE) : row[q].isZero()));
      const rhsOk = next.slice(0, m).every((row) => !row[rhsCol].isNeg());
      const zOk = next.every((row, i) => (i === m ? row[zCol].eq(ONE) : row[zCol].isZero()));
      result.checks.push({
        label: 'Iteration ' + (iter + 1) + ': pivot column ' + labels[q] + ' became a unit column',
        ok: unit,
      });
      result.checks.push({ label: 'Iteration ' + (iter + 1) + ': all right-hand sides remain non-negative', ok: rhsOk });
      result.checks.push({ label: 'Iteration ' + (iter + 1) + ': Z column unchanged (0, …, 0, 1)', ok: zOk });
      cur = next;
    }

    if (result.status === 'optimal') {
      const last = result.steps[result.steps.length - 1];
      const values = new Array(varCount).fill(ZERO);
      last.basis.forEach((col, i) => { values[col] = last.T[i][rhsCol]; });
      const x = values.slice(0, n), s = values.slice(n);
      const z = last.T[m][rhsCol];
      const shadow = last.T[m].slice(n, n + m); // bottom row under slack columns
      // Validation of final answer
      const cx = c.reduce((acc, cj, j) => acc.add(cj.mul(x[j])), ZERO);
      result.checks.push({ label: 'Objective value check: c·x = ' + cx.toString() + ' equals Z = ' + z.toString(), ok: cx.eq(z) });
      const feas = A.every((row, i) => row.reduce((acc, a, j) => acc.add(a.mul(x[j])), ZERO).cmp(b[i]) <= 0);
      result.checks.push({ label: 'Every constraint Ax ≤ b is satisfied by the solution', ok: feas });
      result.checks.push({ label: 'Non-negativity x ≥ 0 holds', ok: x.every((v) => !v.isNeg()) });
      const basicCols = new Set(last.basis);
      const unitBasis = last.basis.every((col, i) => last.T.every((row, r) => (r === i ? row[col].eq(ONE) : row[col].isZero())));
      result.checks.push({ label: 'Each basic variable has a unit column in the final tableau', ok: unitBasis });
      // alternative optima: a non-basic variable with 0 in the bottom row
      const alt = [];
      for (let j = 0; j < varCount; j++) if (!basicCols.has(j) && last.T[m][j].isZero()) alt.push(labels[j]);
      result.solution = { x, s, z, shadow, alternative: alt };
      result.message = 'No negative entries remain in the bottom row, so the current tableau is optimal.';
    }
    return result;
  }

  /* ------------------------------------------------------------------ */
  /* MODULE 2: minimization by the dual method (textbook 6 steps)        */
  /* ------------------------------------------------------------------ */
  /*
   * problem: { c:[Fr], A:[[Fr]], b:[Fr] } — minimize w = c·x s.t. Ax >= b, x >= 0
   * Requires c >= 0 so the dual starts at a feasible origin.
   */
  function solveMinDual(problem) {
    const c = problem.c.map(Fr.of), A = problem.A.map((r) => r.map(Fr.of)), b = problem.b.map(Fr.of);
    const n = c.length, m = b.length;
    const out = { kind: 'min', n, m, c, A, b, status: null, message: '', checks: [] };

    // Step 2: coefficient matrix [A | b ; c | 0]
    const M = A.map((row, i) => row.concat([b[i]]));
    M.push(c.concat([ZERO]));
    out.M = M;
    // Step 3: transpose
    const MT = transpose(M);
    out.MT = MT;
    // Step 4: dual maximization: max z = b·y s.t. A^T y <= c, y >= 0
    const dual = {
      c: MT[n].slice(0, m),                 // bottom row of M^T = b
      A: MT.slice(0, n).map((r) => r.slice(0, m)), // A^T
      b: MT.slice(0, n).map((r) => r[m]),    // last column of M^T = c
    };
    out.dual = dual;

    const negC = c.map((v, j) => (v.isNeg() ? j + 1 : 0)).filter(Boolean);
    if (negC.length) {
      out.status = 'invalid';
      out.message = 'The objective coefficient of x' + negC.join(', x') + ' is negative. In the dual these become negative right-hand sides, so the dual tableau cannot start at the origin. The textbook dual method needs every objective coefficient of the minimization problem to be non-negative.';
      return out;
    }

    // Step 5: solve the dual with the Module 1 algorithm
    const res = solveMax(dual, { v: 'y', s: 's', z: 'z' });
    out.dualResult = res;
    if (res.status === 'unbounded') {
      out.status = 'infeasible';
      out.message = 'The dual maximization problem is unbounded. By the duality theorem, the original minimization problem then has no feasible solution: the constraints Ax ≥ b cannot all be satisfied with x ≥ 0.';
      return out;
    }
    if (res.status !== 'optimal') {
      out.status = res.status;
      out.message = res.message;
      return out;
    }
    // Step 6: x_j = bottom-row entry under slack column s_j, w_min = z_max
    const x = res.solution.shadow.slice();
    const w = res.solution.z;
    out.primal = { x, w };
    out.dualSolution = { y: res.solution.x, z: res.solution.z };
    out.status = 'optimal';
    out.message = 'The minimum of w equals the maximum of the dual objective z.';

    const cx = c.reduce((acc, cj, j) => acc.add(cj.mul(x[j])), ZERO);
    out.checks.push({ label: 'Primal objective c·x = ' + cx.toString() + ' equals dual optimum z = ' + w.toString() + ' (strong duality)', ok: cx.eq(w) });
    const feas = A.every((row, i) => row.reduce((acc, a, j) => acc.add(a.mul(x[j])), ZERO).cmp(b[i]) >= 0);
    out.checks.push({ label: 'Every original constraint Ax ≥ b is satisfied', ok: feas });
    out.checks.push({ label: 'Non-negativity x ≥ 0 holds', ok: x.every((v) => !v.isNeg()) });
    const y = res.solution.x;
    const by = b.reduce((acc, bi, i) => acc.add(bi.mul(y[i])), ZERO);
    out.checks.push({ label: 'Dual objective b·y = ' + by.toString() + ' matches z', ok: by.eq(w) });
    return out;
  }

  /* ------------------------------------------------------------------ */
  /* MODULE 5: graphical method for two variables                        */
  /* ------------------------------------------------------------------ */
  /* sense 'max' -> constraints a1x+a2y <= b ; 'min' -> >= */
  function graphical(problem, sense) {
    const c = problem.c.map(Fr.of), A = problem.A.map((r) => r.map(Fr.of)), b = problem.b.map(Fr.of);
    if (c.length !== 2) return { ok: false, message: 'The graphical method needs exactly two decision variables.' };
    // half-planes in the form a·p <= r
    const real = A.map((row, i) => (sense === 'max'
      ? { a: row[0], b: row[1], r: b[i], name: 'C' + (i + 1) }
      : { a: row[0].neg(), b: row[1].neg(), r: b[i].neg(), name: 'C' + (i + 1) }));
    const axes = [
      { a: ONE.neg(), b: ZERO, r: ZERO, name: 'x1 = 0' },
      { a: ZERO, b: ONE.neg(), r: ZERO, name: 'x2 = 0' },
    ];
    const lines = real.concat(axes);
    const inter = (L1, L2) => {
      const det = L1.a.mul(L2.b).sub(L2.a.mul(L1.b));
      if (det.isZero()) return null;
      return {
        x: L1.r.mul(L2.b).sub(L2.r.mul(L1.b)).div(det),
        y: L1.a.mul(L2.r).sub(L2.a.mul(L1.r)).div(det),
      };
    };
    // bounding box larger than every relevant intersection
    let maxC = ONE;
    for (let i = 0; i < lines.length; i++) for (let j = i + 1; j < lines.length; j++) {
      const p = inter(lines[i], lines[j]);
      if (p && !p.x.isNeg() && !p.y.isNeg()) { if (p.x.gt(maxC)) maxC = p.x; if (p.y.gt(maxC)) maxC = p.y; }
    }
    const raw = maxC.toNumber() * 1.2;
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const nice = [1, 2, 2.5, 5, 10].map((k) => k * mag).find((v) => v >= raw) || raw;
    const box = Fr.of(nice);
    const boxLines = [
      { a: ONE, b: ZERO, r: box, name: 'box-x', box: true },
      { a: ZERO, b: ONE, r: box, name: 'box-y', box: true },
    ];
    const all = lines.concat(boxLines);
    const sat = (p) => all.every((L) => L.a.mul(p.x).add(L.b.mul(p.y)).cmp(L.r) <= 0);
    const verts = [];
    for (let i = 0; i < all.length; i++) for (let j = i + 1; j < all.length; j++) {
      const p = inter(all[i], all[j]);
      if (!p || !sat(p)) continue;
      if (verts.some((v) => v.x.eq(p.x) && v.y.eq(p.y))) continue;
      verts.push(p);
    }
    const onBox = (p) => p.x.eq(box) || p.y.eq(box);
    const evalZ = (p) => c[0].mul(p.x).add(c[1].mul(p.y));
    // order polygon counter-clockwise around its centroid
    const cx = verts.reduce((s, v) => s + v.x.toNumber(), 0) / (verts.length || 1);
    const cy = verts.reduce((s, v) => s + v.y.toNumber(), 0) / (verts.length || 1);
    verts.sort((P, Q) => Math.atan2(P.y.toNumber() - cy, P.x.toNumber() - cx) - Math.atan2(Q.y.toNumber() - cy, Q.x.toNumber() - cx));
    const corners = verts.filter((v) => !onBox(v)).map((v) => ({ x: v.x, y: v.y, z: evalZ(v) }));
    const unboundedRegion = verts.some(onBox);
    // segments of each constraint line inside the box (for plotting)
    const segs = real.map((L, i) => {
      const pts = [];
      const cand = [
        inter(L, { a: ONE, b: ZERO, r: ZERO }), inter(L, { a: ZERO, b: ONE, r: ZERO }),
        inter(L, boxLines[0]), inter(L, boxLines[1]),
      ];
      cand.forEach((p) => {
        if (!p) return;
        if (p.x.isNeg() || p.y.isNeg() || p.x.gt(box) || p.y.gt(box)) return;
        if (pts.some((q) => q.x.eq(p.x) && q.y.eq(p.y))) return;
        pts.push(p);
      });
      return { index: i, pts };
    });
    return {
      ok: true, sense, c, A, b, box, polygon: verts, corners, unboundedRegion,
      feasible: verts.length > 0, segments: segs, evalZ,
    };
  }

  /* ------------------------------------------------------------------ */
  /* Practice helpers                                                    */
  /* ------------------------------------------------------------------ */
  function randInt(lo, hi, rnd) { return lo + Math.floor((rnd || Math.random)() * (hi - lo + 1)); }
  /* Random bounded max problem with at least one iteration, integer data. */
  function randomMaxProblem(n, m, rnd) {
    for (let tries = 0; tries < 200; tries++) {
      const c = Array.from({ length: n }, () => Fr.of(randInt(1, 9, rnd)));
      const A = Array.from({ length: m }, () => Array.from({ length: n }, () => Fr.of(randInt(1, 4, rnd))));
      const b = Array.from({ length: m }, () => Fr.of(randInt(4, 12, rnd) * 2));
      // unique most-negative entry keeps questions unambiguous
      const sorted = c.map((v) => v.toNumber()).sort((a, b2) => b2 - a);
      if (sorted[0] === sorted[1]) continue;
      const res = solveMax({ c, A, b });
      if (res.status !== 'optimal' || res.steps.length < 2) continue;
      const a0 = res.steps[0].analysis;
      if (a0.rowTies.length > 1) continue;
      return { c, A, b, res };
    }
    return null;
  }

  /* ------------------------------------------------------------------ */
  /* Convert a general model into the form the classroom methods need    */
  /* ------------------------------------------------------------------ */
  /*
   * model: { sense:'max'|'min', c:[Fr], constraints:[{a:[Fr], rel:'<='|'>='|'=', b:Fr}] }
   * max  -> every constraint as  a·x <= b  (needs b >= 0 afterwards)
   * min  -> every constraint as  a·x >= b  (dual method; b may be any sign)
   * Returns { ok, method, c, A, b, steps:[text], error }
   */
  function standardize(model) {
    const want = model.sense === 'max' ? '<=' : '>=';
    const other = want === '<=' ? '>=' : '<=';
    const A = [], b = [], steps = [];
    let ok = true, error = '';
    model.constraints.forEach((con, i) => {
      const a = con.a.map(Fr.of), rhs = Fr.of(con.b);
      const k = i + 1;
      if (con.rel === want) { A.push(a); b.push(rhs); return; }
      if (con.rel === other) {
        A.push(a.map((v) => v.neg())); b.push(rhs.neg());
        steps.push('Constraint ' + k + ' uses ' + other + ', so both sides are multiplied by -1 to get ' + want + '.');
        return;
      }
      // equality: split into <= and >=, then flip the wrong-direction copy
      A.push(a); b.push(rhs);
      A.push(a.map((v) => v.neg())); b.push(rhs.neg());
      steps.push('Constraint ' + k + ' is an equation, so it is written as two inequalities (<= and >=); the one in the wrong direction is multiplied by -1.');
    });
    if (model.sense === 'max') {
      const neg = b.map((v, i) => (v.isNeg() ? i + 1 : 0)).filter(Boolean);
      if (neg.length) {
        ok = false;
        error = 'After rewriting, constraint row ' + neg.join(', ') + ' has a negative right-hand side. This happens when a maximization problem has a >= or = constraint with a positive right-hand side. The classroom simplex method starts at the origin, which is not feasible here, so this problem needs the two-phase or Big-M method.';
      }
    }
    return { ok, method: model.sense, c: model.c.map(Fr.of), A, b, steps, error };
  }

  const api = { Fr, ZERO, ONE, transpose, parseProblem, solveMax, solveMinDual, graphical, randomMaxProblem, randInt, standardize };
  root.SimplexEngine = api;
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
})(typeof window !== 'undefined' ? window : globalThis);
